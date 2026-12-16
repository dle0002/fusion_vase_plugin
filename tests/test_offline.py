"""Offline tests of the planning core with synthetic parts.

Run from the add-in folder:  python -m tests.test_offline
A raster check stands in for Fusion's booleans: it subtracts the planned cut
rectangles from the section and counts contours. The add-in's check of the
result (bambu_check, normally on the exported 3MF) runs on those layers too.
"""
import json
import math
import os
import re
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from vasecore import geom, pipeline, report                     # noqa: E402
from vasecore.layers import LayerStack                          # noqa: E402
from vasecore.params import Settings, PATTERN_GRID, PATTERN_SPOKES, TWIST_NONE, TWIST_BOTH  # noqa: E402
from vasecore.section import Section                            # noqa: E402
from vasecore.tools import tool_pieces, in_pieces               # noqa: E402



def circle(cx, cy, r, n=96, cw=False):
    pts = [(cx + r * math.cos(2 * math.pi * k / n), cy + r * math.sin(2 * math.pi * k / n)) for k in range(n)]
    return pts[::-1] if cw else pts


def rect(x0, y0, x1, y1):
    return [(x0, y0), (x1, y0), (x1, y1), (x0, y1)]


class SyntheticSource:
    def __init__(self, shape_fn, height, settings, events=()):
        self.fn = shape_fn
        self.stack = LayerStack(settings.first_layer_height, settings.layer_height, height, settings.bottom_layers)
        self.event_z = list(events)
        self.cache = {}

    def section(self, i):
        if i not in self.cache:
            self.cache[i] = Section(self.fn(self.stack.mids[i]))
        return self.cache[i]


def boxes_at(plan, li):
    """Footprints (start point, dir, length, half width) of the 3D boxes crossing layer li."""
    out = []
    for bx in plan.boxes:
        if bx.first <= li <= bx.last:
            z = plan.stack.mids[li]
            a = geom.add(bx.origin_at(z), geom.mul(bx.dir, bx.start_at(z)))
            out.append((a, bx.dir, bx.tip_at(z) - bx.start_at(z), bx.width * 0.5, bx.shear))
    return out


def lattice_coverage(src, plan):
    """Per wall family (direction, lean): cut slot length / full line length
    through the part, over all spiral layers. A complete lattice is near
    1 minus the stop-short and crossing losses."""
    from vasecore import structural as st
    from vasecore.cuts import CutSet
    fams = {}
    bbox = src.section(plan.stack.first_spiral).bbox
    by_id = {ln.id: ln for ln in plan.lines}
    for li in plan.stack.spiral_layers:
        sec = src.section(li)
        z = plan.stack.mids[li]
        empty = CutSet(sec.index.cell)
        for ln in plan.lines:
            key = (st._dir_key(ln), geom.dot(ln.shear, geom.perp(ln.dir)) > 0)
            full = sum(t1 - t0 for t0, _, t1, _ in st.chords(sec, empty, ln, st.line_extent(ln, bbox, plan.stack.top_z), z))
            fams.setdefault(key, [0.0, 0.0])[1] += full
        for c in plan.struct.get(li, []):
            if c.line is None or c.line < 0:
                continue
            ln = by_id[c.line]
            key = (st._dir_key(ln), geom.dot(ln.shear, geom.perp(ln.dir)) > 0)
            fams.setdefault(key, [0.0, 0.0])[0] += c.length
    return {k: (v[0] / v[1] if v[1] else 0.0) for k, v in fams.items()}


def walls_short(src, plan, layers, plan_lw):
    """Cut ends that should open into void (hole, outside or another cut)
    where a WALL corner of the cut still ends inside material: the slicer then
    sees only one wall of the cut open there. Returns (layer, group, gap)."""
    bad = []
    for li in layers:
        sec = src.section(li)
        z = plan.stack.mids[li]
        here = [bx for bx in plan.boxes if bx.first <= li <= bx.last]
        rects = boxes_at(plan, li)

        def in_other_cut(q, me):
            for (a, d, L, hw, _), bx in zip(rects, here):
                if bx is me:
                    continue
                rel = geom.sub(q, a)
                s_ = geom.dot(rel, d)
                if -1e-6 <= s_ <= L + 1e-6 and abs(geom.cross(d, rel)) <= hw + 1e-6:
                    return True
            return False

        for bx in here:
            if bx.width > plan_lw + 1e-6:
                continue   # wide cuts stay open anyway; the rule is for thin cuts
            o = bx.origin_at(z)
            side = geom.perp(bx.dir)
            ends = [bx.start_at(z)] + ([] if bx.b_tip else [bx.tip_at(z)])
            for s_ in ends:
                for off in (-0.5 * bx.width, 0.5 * bx.width):
                    q = geom.add(geom.add(o, geom.mul(bx.dir, s_)), geom.mul(side, off))
                    if sec.in_material(q) and not in_other_cut(q, bx):
                        hit = sec.nearest_boundary(q, max_radius=0.5)
                        bad.append((li, bx.group, round(hit[0], 3) if hit else None))
    return bad


def tool_mismatches(plan):
    """The 3D tool built from tool_pieces must equal each box's footprint at
    every layer it covers: points just inside are cut, points just outside not."""
    bad = []
    for bx in plan.boxes:
        pieces = tool_pieces(bx)
        side = geom.perp(bx.dir)
        for li in range(bx.first, bx.last + 1):
            z = plan.stack.mids[li]
            o = bx.origin_at(z)
            s0, s1 = bx.start_at(z), bx.tip_at(z)
            hw = bx.width * 0.5
            for t in (0.02, 0.5, 0.98):
                s = s0 + (s1 - s0) * t
                for lat, expect in ((0.0, True), (hw - 0.01, True), (-(hw - 0.01), True),
                                    (hw + 0.02, False), (-(hw + 0.02), False)):
                    q = geom.add(geom.add(o, geom.mul(bx.dir, s)), geom.mul(side, lat))
                    if in_pieces(pieces, (q[0], q[1], z)) != expect:
                        bad.append((bx.group, li, round(t, 2), lat, expect))
            for s, expect in ((s0 - 0.02, False), (s1 + 0.02, False)):
                q = geom.add(o, geom.mul(bx.dir, s))
                if in_pieces(pieces, (q[0], q[1], z)) != expect:
                    bad.append((bx.group, li, 'end', s, expect))
    return bad


def overhang_violations(src, plan, settings):
    """Independent check of the generated boxes: every footprint point in layer
    i must be void in layer i+1, or within r of a boundary or a box there."""
    bad = []
    layers = list(plan.stack.spiral_layers)
    warned = pipeline.expand_to_layers(plan, {li: lp.issues for li, lp in plan.connect.items()})
    roofed = pipeline.expand_to_layers(plan, {li: lp.roofs for li, lp in plan.connect.items()})
    for li in layers[:-1]:
        here = src.section(li)
        up = src.section(li + 1)
        dz = plan.stack.dz(li + 1)
        r = settings.overhang_step(dz) + 1e-6
        above = boxes_at(plan, li + 1)
        # The invariant checked: every overhang is noticed by the planner. A
        # flat roof it recorded (a bridge moving to another slot, a crossing's
        # start-sliver filler, a re-routed slit) is accepted; only those
        # longer than ROOF_WARN_LENGTH are reported as warnings.
        if 'overhang_exceeded' in (warned.get(li) or ()) or 'overhang_exceeded' in (warned.get(li + 1) or ()) \
                or roofed.get(li) or roofed.get(li + 1):
            continue
        here_boxes = [b for b in plan.boxes if b.first <= li <= b.last]
        for (a, d, L, hw, shear), bx in zip(boxes_at(plan, li), here_boxes):
            # Pattern cuts (and their bridges) no wider than a line width may
            # end with a flat top. Connecting cuts are planned per layer and may
            # start, move and end anywhere (only the pattern keeps the limit).
            if bx.kind == 'connect' or bx.kind in ('struct', 'bridge') and bx.width <= settings.line_width + 1e-6:
                continue
            n = max(2, int(L / (r * 0.5)))
            side = geom.perp(d)
            samples = [geom.add(geom.add(a, geom.mul(d, L * k / n)), geom.mul(side, off))
                       for k in range(n + 1) for off in (-0.95 * hw, 0.0, 0.95 * hw)]
            for p in samples:
                # Overshoot into void removes nothing, so it creates no new surface.
                if not here.in_material(p):
                    continue
                # A tilted wall's own lean is by design (45°); follow it up one layer
                # and apply the overhang test to what is left (the cut's end faces).
                q = geom.add(p, geom.mul(shear, dz))
                if not up.in_material(q):
                    continue
                if up.nearest_boundary(q, max_radius=r + 0.01) is not None:
                    continue
                # distance to a box footprint (capsule approximation of its rectangle)
                if any(geom.point_seg_dist(q, b, geom.add(b, geom.mul(bd, bl))) - bh <= r + 0.01
                       for b, bd, bl, bh, _ in above):
                    continue
                bad.append((li, p))
                break
    return bad


def exact_contours(sec, rects):
    """(material pieces, enclosed voids) after removing box footprints, with
    exact polygons (Clipper). A raster splits the hair-thin cusp where two
    cuts meet at a very small angle (e.g. crossing twisted spokes) into
    separate pixels; the exact geometry, like Fusion's section of the result,
    keeps it attached. Falls back to the raster without pyclipper."""
    from vasecore import vasepath
    if not vasepath.available():
        return raster_contours(sec, rects)
    if sec.is_empty:
        return 0, 0
    polys = []
    for a, d, L, hw, _ in rects:
        n = geom.perp(d)
        b = geom.add(a, geom.mul(d, L))
        polys.append([geom.add(a, geom.mul(n, hw)), geom.add(b, geom.mul(n, hw)),
                      geom.add(b, geom.mul(n, -hw)), geom.add(a, geom.mul(n, -hw))])
    outers, holes = vasepath.material_counts(sec, polys)
    return outers, holes


def raster_contours(sec, rects, res=0.025, open_width=None):
    """(material components, enclosed voids) after removing box footprints."""
    if sec.is_empty:
        return 0, 0
    grid, nx, ny, x0, y0 = _grid(sec, rects, res)
    if open_width:
        _open_material(grid, nx, ny, 0.5 * open_width / res)
    return _count(grid, nx, ny)


def _grid(sec, rects, res):
    """Raster of the section's material minus the cut footprints."""
    x0, y0, x1, y1 = sec.bbox
    x0 -= 1; y0 -= 1; x1 += 1; y1 += 1
    nx, ny = int((x1 - x0) / res) + 1, int((y1 - y0) / res) + 1
    # Material per row by scanline (even-odd), then remove cut rectangles.
    grid = [bytearray(nx) for _ in range(ny)]
    edges = [(lp.pts[i], lp.pts[(i + 1) % len(lp.pts)]) for lp in sec.loops for i in range(len(lp.pts))]
    for j in range(ny):
        y = y0 + (j + 0.5) * res
        xs = []
        for a, b in edges:
            if (a[1] > y) != (b[1] > y):
                xs.append(a[0] + (y - a[1]) * (b[0] - a[0]) / (b[1] - a[1]))
        xs.sort()
        row = grid[j]
        for k in range(0, len(xs) - 1, 2):
            i0 = max(0, int(math.ceil((xs[k] - x0) / res - 0.5)))
            i1 = min(nx - 1, int(math.floor((xs[k + 1] - x0) / res - 0.5)))
            for i in range(i0, i1 + 1):
                row[i] = 1
    for a, d, L, hw, _ in rects:
        corners = [geom.add(a, geom.mul(geom.perp(d), hw)), geom.add(a, geom.mul(geom.perp(d), -hw))]
        corners += [geom.add(c, geom.mul(d, L)) for c in corners]
        bx = geom.bbox_of(corners)
        for j in range(max(0, int((bx[1] - y0) / res) - 1), min(ny, int((bx[3] - y0) / res) + 2)):
            y = y0 + (j + 0.5) * res
            for i in range(max(0, int((bx[0] - x0) / res) - 1), min(nx, int((bx[2] - x0) / res) + 2)):
                x = x0 + (i + 0.5) * res
                rel = (x - a[0], y - a[1])
                s = geom.dot(rel, d)
                if 0.0 <= s <= L and abs(geom.cross(d, rel)) <= hw:
                    grid[j][i] = 0
    return grid, nx, ny, x0, y0


def _count(grid, nx, ny):
    """(material components, enclosed voids) of a raster."""
    def components(val, neigh):
        seen = [bytearray(nx) for _ in range(ny)]
        comps = []
        for j in range(ny):
            for i in range(nx):
                if grid[j][i] != val or seen[j][i]:
                    continue
                touches = False
                size = 0
                stack = [(i, j)]
                seen[j][i] = 1
                while stack:
                    ci, cj = stack.pop()
                    size += 1
                    if ci in (0, nx - 1) or cj in (0, ny - 1):
                        touches = True
                    for di, dj in neigh:
                        ni, nj = ci + di, cj + dj
                        if 0 <= ni < nx and 0 <= nj < ny and not seen[nj][ni] and grid[nj][ni] == val:
                            seen[nj][ni] = 1
                            stack.append((ni, nj))
                # A few pixels are sampling artefacts at thin corner-wedge tips.
                if size > MIN_PIXELS:
                    comps.append(touches)
        return comps

    n4 = [(1, 0), (-1, 0), (0, 1), (0, -1)]
    n8 = n4 + [(1, 1), (1, -1), (-1, 1), (-1, -1)]
    mat = components(1, n8)
    voids = components(0, n4)
    return len(mat), sum(1 for t in voids if not t)


MIN_PIXELS = 4
SKIN_LIMIT = 1.0   # mm: longest strip of lost skin allowed (junction wedges are far shorter)


def _distance_to(grid, nx, ny, target):
    """Chamfer distance (pixels) from every pixel to the nearest pixel == target."""
    inf = 1e9
    s2 = math.sqrt(2.0)
    d = [[0.0 if grid[j][i] == target else inf for i in range(nx)] for j in range(ny)]
    for j in range(ny):
        row, up = d[j], d[j - 1] if j > 0 else None
        for i in range(nx):
            v = row[i]
            if v == 0.0:
                continue
            if i > 0 and row[i - 1] + 1.0 < v:
                v = row[i - 1] + 1.0
            if up is not None:
                if up[i] + 1.0 < v:
                    v = up[i] + 1.0
                if i > 0 and up[i - 1] + s2 < v:
                    v = up[i - 1] + s2
                if i + 1 < nx and up[i + 1] + s2 < v:
                    v = up[i + 1] + s2
            row[i] = v
    for j in range(ny - 1, -1, -1):
        row, dn = d[j], d[j + 1] if j + 1 < ny else None
        for i in range(nx - 1, -1, -1):
            v = row[i]
            if v == 0.0:
                continue
            if i + 1 < nx and row[i + 1] + 1.0 < v:
                v = row[i + 1] + 1.0
            if dn is not None:
                if dn[i] + 1.0 < v:
                    v = dn[i] + 1.0
                if i + 1 < nx and dn[i + 1] + s2 < v:
                    v = dn[i + 1] + s2
                if i > 0 and dn[i - 1] + s2 < v:
                    v = dn[i - 1] + s2
            row[i] = v
    return d


def _open_material(grid, nx, ny, radius):
    """Morphological opening of the material: keep only what a line of
    width 2*radius (pixels) can cover, as the slicer's single wall does."""
    to_void = _distance_to(grid, nx, ny, 0)
    core = [bytearray(1 if grid[j][i] and to_void[j][i] > radius else 0 for i in range(nx)) for j in range(ny)]
    to_core = _distance_to(core, nx, ny, 1)
    for j in range(ny):
        for i in range(nx):
            if grid[j][i] and to_core[j][i] > radius:
                grid[j][i] = 0


def skin_loss(sec, rects, line_width, res=0.04):
    """Longest connected strip (mm) of material within one line width of the
    part's own surfaces (outside or holes) that the slicer would drop: lost
    skin, e.g. a cut running along a face closer than a line width. Corner
    wedges at cut junctions lose only tiny spots and do not count."""
    if sec.is_empty:
        return 0.0
    grid, nx, ny, x0, y0 = _grid(sec, rects, res)
    before = [bytearray(row) for row in grid]
    _open_material(grid, nx, ny, 0.5 * 0.9 * line_width / res)
    lost = set()
    for j in range(ny):
        for i in range(nx):
            if before[j][i] and not grid[j][i]:
                p = (x0 + (i + 0.5) * res, y0 + (j + 0.5) * res)
                if sec.nearest_boundary(p, max_radius=line_width) is not None:
                    lost.add((i, j))
    longest = 0.0
    seen = set()
    for start in lost:
        if start in seen:
            continue
        seen.add(start)
        stack, xs, ys = [start], [], []
        while stack:
            i, j = stack.pop()
            xs.append(i)
            ys.append(j)
            for di in (-1, 0, 1):
                for dj in (-1, 0, 1):
                    q = (i + di, j + dj)
                    if q in lost and q not in seen:
                        seen.add(q)
                        stack.append(q)
        longest = max(longest, (max(xs) - min(xs) + 1) * res, (max(ys) - min(ys) + 1) * res)
    return longest


def wall_path_loops(sec, rects, line_width):
    """Loops of the single-wall path a vase slicer prints: the material
    (section minus cut footprints, exact polygons) inset by half a line width
    with mitred corners. A continuous spiral needs exactly one loop."""
    import pyclipper
    S = 1e6
    if sec.is_empty:
        return 0
    c = pyclipper.Pyclipper()
    c.AddPaths([[(int(x * S), int(y * S)) for x, y in lp.pts] for lp in sec.loops], pyclipper.PT_SUBJECT, True)
    cutp = []
    for a, d, L, hw, _ in rects:
        n = geom.perp(d)
        pts = [geom.add(a, geom.mul(n, hw)), geom.add(geom.add(a, geom.mul(d, L)), geom.mul(n, hw)),
               geom.add(geom.add(a, geom.mul(d, L)), geom.mul(n, -hw)), geom.add(a, geom.mul(n, -hw))]
        cutp.append([(int(x * S), int(y * S)) for x, y in pts])
    if cutp:
        c.AddPaths(cutp, pyclipper.PT_CLIP, True)
        mat = c.Execute(pyclipper.CT_DIFFERENCE, pyclipper.PFT_EVENODD, pyclipper.PFT_NONZERO)
    else:
        mat = c.Execute(pyclipper.CT_UNION, pyclipper.PFT_EVENODD, pyclipper.PFT_EVENODD)
    o = pyclipper.PyclipperOffset(miter_limit=3.0)
    o.AddPaths(mat, pyclipper.JT_MITER, pyclipper.ET_CLOSEDPOLYGON)
    return len(o.Execute(-0.5 * line_width * S))


def uncut_wall_mismatch(sec, line_width):
    """Wall path loops minus material loops of the uncut section (0 when the
    slicer prints the part as modelled)."""
    return wall_path_loops(sec, [], line_width) - sum(exact_contours(sec, []))


def no_worse(after, before):
    """A slicer-vs-CAD difference is no worse than the uncut section's: it
    lies between 0 and that difference."""
    return min(0, before) <= after <= max(0, before)


def slicer_contours(sec, rects, line_width, res=0.04):
    """Contours as the slicer sees them: material narrower than one line
    width is dropped before counting (a 10 % margin allows for pixels)."""
    return raster_contours(sec, rects, res=res, open_width=0.9 * line_width)


def bambu_findings(src, plan, layers, settings, explain=True):
    """{layer: findings} of bambu_check.check_layer on the planned layers
    (the section minus the cut boxes at the layer middle): what Bambu Studio
    would leave out, as the add-in reports it from the exported mesh."""
    from vasecore import bambu_check, vasepath
    out = {}
    for li in layers:
        polys = []
        for a, d, L, hw, _ in boxes_at(plan, li):
            polys.append(geom.rect_corners(a, geom.add(a, geom.mul(d, L)), 2 * hw))
        mat = vasepath._material(src.section(li), polys)
        loops = [[(x / vasepath.SCALE, y / vasepath.SCALE) for x, y in q] for q in mat]
        items, _ = bambu_check.check_layer(loops, settings.slicer_wall_width, settings.slice_closing_radius)
        for f in items:
            f['z'] = plan.stack.mids[li]
        if items:
            out[li] = items
    if explain:
        report.explain_holes(out, plan, [], settings)
    return out


def run_case(name, shape_fn, height, settings, check_layers=None, events=(), expect=None):
    t = time.time()
    src = SyntheticSource(shape_fn, height, settings, events)
    plan = pipeline.plan(src, settings)
    layers = check_layers or list(plan.stack.spiral_layers)
    final = {}
    for li in plan.stack.spiral_layers:
        final[li] = 1  # optimistic default, overwritten for checked layers
    bad = []
    for li in layers:
        mat, voids = exact_contours(src.section(li), boxes_at(plan, li))
        final[li] = mat + voids
        if mat + voids != 1:
            bad.append((li, mat, voids))
    # What the slicer sees: material thinner than a line width is dropped.
    # (relative to the uncut section: where the part itself has a neck or a
    # speck the slicer drops, the cuts must not make the difference worse)
    slicer_bad = []
    for li in layers:
        sec = src.section(li)
        mat, voids = slicer_contours(sec, boxes_at(plan, li), settings.line_width)
        if (mat + voids != 1) != (final[li] != 1) and not no_worse(
                mat + voids - final[li], sum(slicer_contours(sec, [], settings.line_width)) - sum(exact_contours(sec, []))):
            slicer_bad.append((li, mat, voids))
    skin = [(li, round(v, 2)) for li in layers
            for v in [skin_loss(src.section(li), boxes_at(plan, li), settings.line_width)] if v > SKIN_LIMIT]
    short = walls_short(src, plan, layers, settings.line_width)
    # the real vase criterion: the inset wall path is one loop
    # Where the part itself already has a neck or speck the slicer prints
    # differently, the cuts must only change the wall path like the material.
    path_bad = [(li, n) for li in layers if final[li] == 1
                for n in [wall_path_loops(src.section(li), boxes_at(plan, li), settings.line_width)]
                if n != 1 and not no_worse(n - final[li], uncut_wall_mismatch(src.section(li), settings.line_width))]
    below = [li for li in range(plan.stack.first_spiral) if boxes_at(plan, li)]
    over = overhang_violations(src, plan, settings)
    tool_bad = tool_mismatches(plan)
    found = bambu_findings(src, plan, layers, settings)
    status, text, summary = report.build(plan, settings, found, [], {'component': name})
    dt = time.time() - t
    ok = not below and not over and not tool_bad and not slicer_bad and not skin and not short and not path_bad
    if expect is not None:
        ok = ok and expect(plan, summary, bad)
    if path_bad:
        print(f'    vase wall path splits (layer, loops): {path_bad[:6]}')
    if short:
        print(f'    cut wall stops short of the boundary it should open into (layer, cut, gap mm): {short[:5]}')
    if below or over or tool_bad or slicer_bad or skin:
        print(f'    cuts in bottom layers: {below[:5]}  overhang violations: {over[:5]}  '
              f'3D tool mismatches: {tool_bad[:5]}  slicer-view contour differs: {slicer_bad[:5]}  '
              f'skin lost (layer, strip mm): {skin[:5]}')
    print(f'[{"PASS" if ok else "FAIL"}] {name}: status={status}, planned={len(plan.planned)}/{len(plan.stack)}, '
          f'slits={summary["connecting_slits"]}, ext={summary["exterior_openings"]}, '
          f'struct={summary["structural_cuts"]}, boxes={len(plan.boxes)}, bad={bad[:3]} ({dt:.1f}s)')
    if not ok:
        print(text)
    return ok, plan, text


# The cases were written for these values; the add-in's defaults changed since
# (0.45 mm line width, 3 solid bottom layers, 0.1 mm structural cuts).
TEST_DEFAULTS = {'line_width': 0.4, 'bottom_layers': 1, 'struct_width': 0.6}


def settings_file_checks():
    """Settings files round-trip, and Bambu Studio presets give the slicer-related settings."""
    import json
    import tempfile
    import zipfile
    from vasecore import settings_file
    ok = True
    tmp = tempfile.mkdtemp()
    s = Settings(pattern=PATTERN_GRID, grid_spacing=30.0, line_width=0.47, struct_width=0.2, report_timing=True)
    path = os.path.join(tmp, 'shared.json')
    settings_file.save(path, s, source='test')
    fields, _, kind = settings_file.load(path)
    ok &= settings_file.merge(Settings(), fields, kind).to_dict() == s.to_dict()

    # A bundle like Bambu Studio's "Export preset bundle": a vase preset that sets
    # its values, and one that inherits them from a system preset not in the export.
    vase = {'name': '0.20mm Standard @BBL X1C - vase', 'inherits': '0.20mm Standard @BBL X1C',
            'layer_height': '0.25', 'initial_layer_print_height': '0.3', 'bottom_shell_layers': '2',
            'outer_wall_line_width': '0.47', 'slice_closing_radius': '0.049', 'spiral_mode': '1'}
    other = {'name': '0.16mm Optimal @BBL X1C - mine', 'inherits': '0.16mm Optimal @BBL X1C', 'line_width': '0.45'}
    printer = {'name': 'Bambu Lab X1 Carbon 0.4 nozzle', 'nozzle_diameter': ['0.4']}
    bundle = os.path.join(tmp, 'test.bbscfg.zip')
    with zipfile.ZipFile(bundle, 'w') as z:
        z.writestr('process/a.json', json.dumps(other))
        z.writestr('process/b.json', json.dumps(vase))
        z.writestr('printer/p.json', json.dumps(printer))
        z.writestr('bundle_structure.json', json.dumps({'process_config': ['process/a.json', 'process/b.json'],
                                                        'printer_config': ['printer/p.json']}))
    fields, notes, kind = settings_file.load(bundle)          # the Spiral vase preset is picked
    want = {'nozzle': 0.4, 'layer_height': 0.25, 'first_layer_height': 0.3, 'bottom_layers': 2,
            'line_width': 0.5, 'connect_width': 0.15, 'struct_width': 0.15, 'slicer_wall_width': 0.47,
            'slice_closing_radius': 0.049}
    ok &= fields == want
    merged = settings_file.merge(Settings(struct_width=0.3), fields, kind)
    ok &= merged.struct_width == 0.3 and merged.connect_width == 0.15    # widths only raised
    fields, notes, _ = settings_file.load(bundle, process='Optimal')   # inherited values come from defaults
    ok &= fields['layer_height'] == 0.16 and fields['bottom_layers'] == 3 and fields['line_width'] == 0.48
    ok &= any('inherits' in n for n in notes) and any('Spiral vase' in n for n in notes)
    print(f'[{"PASS" if ok else "FAIL"}] settings files and Bambu Studio presets')
    return bool(ok)


def batching_checks():
    """Cut tools are joined into batches for one subtraction each: every cut
    exactly once, tools of a batch never within 0.05 mm, extents contain the tools."""
    from vasecore.tools import batch_groups, box_extent, _apart
    s = base(pattern=PATTERN_GRID, grid_spacing=3.0)
    holes = lambda z: [rect(-10, -10, 10, 10)] + [circle(-5 + i * 5, -5 + j * 5, 1.2, n=40, cw=True)
                                                  for i in range(3) for j in range(3)]
    plan = pipeline.plan(SyntheticSource(holes, 3.0, s), s)
    groups = {}
    for bx in plan.boxes:
        groups.setdefault((bx.group, bx.kind), []).append(bx)
    batches = batch_groups(groups, 30)
    flat = [k for b in batches for k in b]
    ok = sorted(flat) == sorted(groups) and len(flat) == len(set(flat)) and all(len(b) <= 30 for b in batches)
    ok &= all(_apart(box_extent(x), box_extent(y), 0.05) for b in batches for i, k1 in enumerate(b)
              for k2 in b[i + 1:] for x in groups[k1] for y in groups[k2])
    for bx in plan.boxes:
        e, pieces = box_extent(bx), tool_pieces(bx)
        for z in (bx.z0, 0.5 * (bx.z0 + bx.z1), bx.z1):
            o = bx.origin_at(z)
            for s_ in (bx.start_at(z), bx.tip_at(z)):
                p = (o[0] + bx.dir[0] * s_, o[1] + bx.dir[1] * s_, z)
                if in_pieces(pieces, p) and not (e[0] - 1e-6 <= p[0] <= e[3] + 1e-6 and e[1] - 1e-6 <= p[1] <= e[4] + 1e-6):
                    ok = False
    print(f'[{"PASS" if ok else "FAIL"}] cut tools batched for subtraction: {len(groups)} cuts -> '
          f'{len(batches)} subtractions')
    return bool(ok)


def bambu_checks():
    """The check of the result, the way Bambu Studio slices it in vase mode:
    a mesh is sliced at the layer middles (loops through its edges), and per
    layer an unconnected hole is reported as filled, a second island as
    dropped, a neck the wall cannot pass as a split (with its width), a slit
    narrower than twice the gap closing radius as closed; a 3MF file with a
    placement transform is read back with that transform applied."""
    import tempfile
    import zipfile
    from vasecore import bambu_check as bc

    def prism(poly, z0, z1):
        """Side walls of a prism (caps are never cut at a layer middle)."""
        n = len(poly)
        v = [(x, y, z0) for x, y in poly] + [(x, y, z1) for x, y in poly]
        f = []
        for i in range(n):
            j = (i + 1) % n
            f += [(i, j, j + n), (i, j + n, i + n)]
        return v, f

    def merge(*meshes):
        verts, tris = [], []
        for v, f in meshes:
            b = len(verts)
            verts += v
            tris += [(a + b, c + b, d + b) for a, c, d in f]
        return verts, tris

    def kinds(loops, closing=0.049):
        return {f['kind']: f for f in bc.check_layer(loops, 0.42, closing)[0]}

    ok = True
    # a block with a hole through it: sliced at three heights, the hole is filled
    v, f = merge(prism(rect(-10, -5, 10, 5), 0, 2), prism(rect(-2, -2, 2, 2), 0, 2))
    sliced = bc.slice_mesh(v, f, [0.3, 1.0, 1.7])
    ok &= all(len(loops) == 2 and not joined for loops, joined in sliced.values())
    got = kinds(sliced[1][0])
    ok &= set(got) == {'hole'} and geom.dist(got['hole']['at'], (0, 0)) < 0.1
    # the same hole joined to the outside by a 0.2 mm slit: nothing to report
    slit = [(-10, -5), (-0.1, -5), (-0.1, -2), (-2, -2), (-2, 2), (2, 2), (2, -2), (0.1, -2), (0.1, -5),
            (10, -5), (10, 5), (-10, 5)]
    ok &= not kinds([slit])
    # a 0.08 mm slit is closed by the gap closing radius (0.049 mm): the hole is filled again
    narrow = [(x * 0.4 if abs(x) == 0.1 else x, y) for x, y in slit]
    ok &= set(kinds([narrow])) == {'hole'} and not kinds([narrow], closing=0.0)
    # two islands: the smaller is dropped
    ok &= set(kinds([rect(-10, -5, -1, 5), rect(1, -5, 10, 5)])) == {'island'}
    # two squares joined by a 0.3 mm neck: the wall splits there
    neck = kinds([[(-6, -3), (-0.5, -3), (-0.5, -0.15), (0.5, -0.15), (0.5, -3), (6, -3), (6, 3), (0.5, 3),
                   (0.5, 0.15), (-0.5, 0.15), (-0.5, 3), (-6, 3)]])
    ok &= set(neck) == {'neck'} and geom.dist(neck['neck']['at'], (0, 0)) < 0.2 and '0.30 mm' in neck['neck']['title']
    # a 3MF with the mesh moved by its build item transform (here: up 5 mm, along x 1 mm)
    v, f = prism(rect(-10, -5, 10, 5), 0, 2)
    model = ('<?xml version="1.0" encoding="UTF-8"?><model unit="millimeter" '
             'xmlns="http://schemas.microsoft.com/3dmanufacturing/core/2015/02"><resources><object id="1" '
             'type="model"><mesh><vertices>' + ''.join(f'<vertex x="{x}" y="{y}" z="{z}"/>' for x, y, z in v)
             + '</vertices><triangles>' + ''.join(f'<triangle v1="{a}" v2="{b}" v3="{c}"/>' for a, b, c in f)
             + '</triangles></mesh></object></resources><build><item objectid="1" '
             'transform="1 0 0 0 1 0 0 0 1 1 0 5"/></build></model>')
    path = os.path.join(tempfile.mkdtemp(), 'part.3mf')
    with zipfile.ZipFile(path, 'w') as z:
        z.writestr('3D/3dmodel.model', model)
    verts, tris = bc.read_3mf(path)
    ok &= len(tris) == len(f) and min(p[2] for p in verts) == 5.0 and min(p[0] for p in verts) == -9.0
    stack = LayerStack(0.2, 0.2, 2.0, 1)
    found, views, counts, z0 = bc.check_mesh(verts, tris, stack, 0.42, 0.049)
    ok &= z0 == 5.0 and not found and all(n == 1 for n in counts.values())
    print(f'[{"PASS" if ok else "FAIL"}] Bambu-style check: holes filled, islands dropped, necks split, '
          f'narrow slits closed, 3MF read with its transform')
    return bool(ok)


def unjoined_checks():
    """Why a feature Bambu fills is not joined, from the plan and the cuts:
    its cut failed in Fusion, no cut could be planned, its cut was made but
    Bambu closes it (narrower than twice the gap closing radius), or the
    planner did not see it."""
    s = base()
    src = SyntheticSource(lambda z: [circle(0, 0, 5), circle(2, 0, 1.2, cw=True)], 2.0, s)
    plan = pipeline.plan(src, s)
    li = 5
    boxes = plan.boxes

    def why(plan_, failures, settings):
        found = bambu_findings(src, plan_, [li], settings, explain=False)
        report.explain_holes(found, plan_, failures, settings)
        return {f['kind'] for f in found.get(li, ())}

    ok = True
    # the connecting cut was planned but Fusion could not make it
    cut = next(bx for bx in boxes if bx.kind == 'connect')
    plan.boxes = [bx for bx in boxes if bx is not cut]
    found = bambu_findings(src, plan, [li], s, explain=False)
    plan.boxes = boxes
    report.explain_holes(found, plan, [(cut.group, cut.kind, cut.first, cut.last)], s)
    ok &= {f['kind'] for f in found.get(li, ())} == {report.HOLE_CUT_FAILED}
    # no cut could be planned (the planner's unjoined hole) / the planner did not see it
    plan.boxes = []
    plan.connect[li].unjoined = [src.section(li).loops[1].pts]
    ok &= why(plan, [], s) == {report.HOLE_NO_CUT}
    plan.connect[li].unjoined = []
    ok &= why(plan, [], s) == {report.HOLE_UNPLANNED}
    plan.boxes = boxes
    # the 0.1 mm cut is made, but Bambu's gap closing (radius 0.06 mm) closes it
    ok &= why(plan, [], base(slice_closing_radius=0.06)) == {report.HOLE_CUT_CLOSED}
    ok &= not why(plan, [], s)
    print(f'[{"PASS" if ok else "FAIL"}] unjoined features explained: cut failed, no cut planned, cut closed, '
          f'not seen by the planner')
    return bool(ok)


def prefer_below_checks():
    """A hole slides from near the left wall to near the right one. Its
    connecting cut goes to the nearer wall, but stays in the place of the cut
    below until that is more than `prefer_below` longer than the shortest."""
    ok = True
    out = []
    for keep, switch_x in ((0.0, 0.0), (5.0, 2.5)):
        s = base(prefer_below=keep)
        hole_x = lambda z: -6.0 + 3.0 * z
        src = SyntheticSource(lambda z: [rect(-10, -20, 10, 20), circle(hole_x(z), 0, 1, cw=True)], 4.0, s)
        plan = pipeline.plan(src, s)
        sides = []
        for li in plan.planned:
            cuts = plan.connect[li].cuts
            ok &= len(cuts) == 1
            if cuts:
                c = cuts[0]
                sides.append((hole_x(plan.stack.mids[li]), 'left' if min(c.a[0], c.b[0]) < hole_x(plan.stack.mids[li]) - 0.5
                              else 'right'))
        flip = next((x for (x, side), (_, prev) in zip(sides[1:], sides) if side != prev), None)
        out.append(flip)
        # switches once, on the first layer past the expected hole position
        ok &= flip is not None and switch_x <= flip <= switch_x + 0.6 + 1e-6
        ok &= sum(1 for (_, a), (_, b) in zip(sides, sides[1:]) if a != b) == 1
    print(f'[{"PASS" if ok else "FAIL"}] the cut below is kept while at most "prefer the cut below" longer: '
          f'switches sides at hole x {out[0]} (0 mm) and {out[1]} (5 mm)')
    return bool(ok)


def overhang_checks():
    """Walls printed over nothing (vase mode prints only the wall): found where
    a hole starts, where the outside leans out or a hole closes faster than the
    overhang limit; nothing on straight or gently sloped walls. Told apart by
    cause; a new slit is grown in from below instead of starting over nothing;
    a new lattice slot is not reported; overhangs over 5 mm listed apart. Also
    found on a sliced mesh, as the add-in does (bambu_check layer hook)."""
    import xml.etree.ElementTree as ET
    from vasecore import vasepath as vp, report_view, bambu_check

    def track(shape, height, cuts=lambda z: ()):
        s = base(line_width=0.45)
        tr = vp.OverhangTracker(s.line_width)
        zs = [0.1 + 0.2 * k for k in range(int(round(height / 0.2)))]
        tr.solid(vp.layer_material(Section(shape(zs[0]))))
        for li, z in enumerate(zs[1:], start=1):
            sec = Section(shape(z))
            tr.layer(li, vp._material(sec, [p for _, p in cuts(z)]), s.overhang_step(0.2), sec, cuts(z))
        return tr

    def cone(deg):
        return lambda z: [circle(0, 0, 4 + z * math.tan(math.radians(deg)), n=180)]
    straight = track(lambda z: [circle(0, 0, 5)], 4.0).items
    starts_tr = track(lambda z: [circle(0, 0, 5)] + ([circle(1, 0, 2, cw=True)] if z > 2.0 else []), 4.0)
    starts = starts_tr.items
    gentle, steep_tr = track(cone(30), 4.0).items, track(cone(60), 4.0)
    steep = steep_tr.items
    closing = track(lambda z: [circle(0, 0, 6), circle(0, 0, max(0.5, 3 - z * math.tan(math.radians(60))),
                                                          n=120, cw=True)], 3.0).items
    widening = track(lambda z: [circle(0, 0, 8), circle(0, 0, 1 + z * math.tan(math.radians(60)), n=120, cw=True)],
                     3.0).items
    ok = not straight and not gentle
    ok &= {(li, kind) for li, kind, *_ in starts} == {(10, 'internal feature')}  # the layer the hole starts
    ok &= bool(steep) and {kind for _, kind, *_ in steep} == {'outer surface'}
    ok &= bool(closing) and {kind for _, kind, *_ in closing} == {'internal feature'}
    ok &= bool(widening) and {kind for _, kind, *_ in widening} == {'internal feature'}
    # a slit from a hole appearing at once (as before lead-ins): a connecting cut
    holed = lambda z: [circle(0, 0, 5), circle(-2, 1, 1, cw=True)]
    slit = geom.rect_corners((-2.9, 1.44), (-4.6, 2.35), 0.1)
    sudden = track(holed, 4.0, lambda z: [('connect', slit)] if z > 2.0 else []).items
    ok &= {(li, kind) for li, kind, *_ in sudden} == {(10, 'connecting cut')}
    # a lattice slot starting from the outer wall: new on its layer, not reported
    slot = geom.rect_corners((5.0, 0.3), (-4.0, 0.3), 0.6)
    starting = track(lambda z: [circle(0, 0, 5)], 4.0, lambda z: [('pattern', slot)] if z > 2.0 else []).items
    ok &= not starting

    # with the planned cuts: what an overhang belongs to
    def planned(shape, height, s, events=()):
        src = SyntheticSource(shape, height, s, events)
        plan = pipeline.plan(src, s)
        st = plan.stack
        connect_at = pipeline.expand_to_layers(plan, {li: lp.cuts for li, lp in plan.connect.items()})

        def footprints(li):
            return ([('connect', vp.footprint(c)) for c in connect_at.get(li) or ()]
                    + [('pattern', vp.footprint(c)) for c in plan.struct.get(li, []) + plan.bridges.get(li, [])])

        def mat(li):
            return vp._material(src.section(li), [p for _, p in footprints(li)])
        tr = vp.OverhangTracker(s.line_width)
        tr.solid(mat(st.first_spiral - 1))
        for li in st.spiral_layers:
            tr.layer(li, mat(li), s.overhang_step(st.dz(li)), src.section(li), footprints(li))
        return tr.items, src
    late, _ = planned(lambda z: [circle(0, 0, 5)] + ([circle(-2, 1, 1, cw=True)] if z > 2.0 else []), 4.0,
                      base(), events=[2.0])
    # the hole starts, and its connecting cut starts with it (no lead-ins: it may start on any layer)
    ok &= 'internal feature' in {kind for _, kind, *_ in late}
    ok &= {kind for _, kind, *_ in late} <= {'internal feature', 'connecting cut'}
    holes9 = lambda z: [rect(-10, -10, 10, 10)] + [circle(-5 + i * 5, -5 + j * 5, 1.2, n=40, cw=True)
                                                  for i in range(3) for j in range(3)]
    plate, plate_src = planned(holes9, 3.0, base(pattern=PATTERN_GRID, grid_spacing=3.0))
    for li, kind, _, _, pt in plate:
        sec = plate_src.section(li)
        near = any(sec.nearest_boundary(pt, loop_id=h, max_radius=2.0) is not None
                   for isl in sec.islands for h in isl.holes)
        ok &= not (kind == 'pattern cut' and near)       # pattern-cut overhangs by holes are not reported

    # the report page: every overhang range covered, valid SVG, red toolpath drawn
    stack = LayerStack(0.2, 0.2, 4.0, 1)
    for tr in (starts_tr, steep_tr):
        rs = report.overhang_ranges(tr.items)
        entries, covered = report_view.overhang_entries(rs, tr.views, stack)
        page = report_view.page('test', [], [], entries, 0.45, 45.0, len(rs))
        svgs = [m.group(0) for m in re.finditer(r'<svg.*?</svg>', page, re.S)]
        ok &= covered == len(rs) and all(e['view'] is not None for e in entries)
        ok &= len(svgs) == 2 * len(entries) + 1 and 'class="red"' in page
        for svg in svgs:
            ET.fromstring(svg)          # well-formed
    # errors on the page: what Bambu leaves out, circled and numbered, next to the overhangs tab
    items, view = bambu_check.check_layer([circle(-4, 0, 2), circle(4, 0, 1.5)], 0.42, 0.049)
    for f in items:
        f['z'] = stack.mids[5]
    errors = report_view.layer_entries([(5, 7, ['island'])], {5: view}, stack, report.REASON_TEXT, {5: items})
    page = report_view.page('test', errors, [], [], 0.45, 45.0)
    # overhangs over 5 mm listed apart from the short ones, long first
    items = [(3, 'pattern cut', 2.0, 0.2, (0.0, 0.0)), (8, 'connecting cut', 6.5, 0.6, (1.0, 1.0)),
             (12, 'internal feature', 4.0, 0.4, (2.0, 2.0))]
    s = base()
    plan = pipeline.plan(SyntheticSource(lambda z: [circle(0, 0, 5)], 4.0, s), s)
    _, text, sm = report.build(plan, s, {}, [], {}, overhangs=items)
    ok &= sm['overhang_ranges'] == 3 and sm['long_overhangs'] == 1 and sm['internal_overhangs'] == 1
    ok &= text.index('Longer than 5 mm') < text.index('connecting cut') < text.index('Up to 5 mm')
    entries, _ = report_view.overhang_entries(report.overhang_ranges(items), {}, stack)
    ok &= [e['long'] for e in entries] == [True, False, False]
    two = report_view.page('test', [], [], entries, 0.45, 45.0)
    ok &= two.index('Longer than 5 mm (1)') < two.index('Up to 5 mm, short') < two.index('Layer 13')
    ok &= errors[0]['label'] == 'Layers 6–8' and 'Separate piece dropped' in page and 'class="mark"' in page
    for svg in re.findall(r'<svg.*?</svg>', page, re.S):
        ET.fromstring(svg)
    # on a sliced mesh (as the add-in finds them): a block with a pocket starting at z 1 mm
    def prism(poly, z0, z1):
        n = len(poly)
        v = [(x, y, z0) for x, y in poly] + [(x, y, z1) for x, y in poly]
        return v, [f for i in range(n) for f in ((i, (i + 1) % n, (i + 1) % n + n), (i, (i + 1) % n + n, i + n))]
    outer, pocket = prism(rect(-10, -10, 10, 10), 0.0, 2.0), prism(circle(0, 0, 4, n=60), 1.0, 2.0)
    verts = outer[0] + pocket[0]
    tris = outer[1] + [(a + len(outer[0]), b + len(outer[0]), c + len(outer[0])) for a, b, c in pocket[1]]
    mstack = LayerStack(0.2, 0.2, 2.0, 1)
    mtr = vp.OverhangTracker(0.42)

    def hook(li, mat):
        if li < mstack.first_spiral:
            mtr.solid(mat)
        else:
            mtr.layer(li, mat, base().overhang_step(mstack.dz(li)), Section([rect(-10, -10, 10, 10)]
                      + ([circle(0, 0, 4, cw=True)] if mstack.mids[li] > 1.0 else [])))
    bambu_check.check_mesh(verts, tris, mstack, 0.42, 0.049, layer_hook=hook)
    ok &= {(li, kind) for li, kind, *_ in mtr.items} == {(5, 'internal feature')}
    print(f'[{"PASS" if ok else "FAIL"}] overhangs: walls printed over nothing below (also on a sliced mesh); '
          f'report page with pictures')
    return bool(ok)


def planned_overhangs(src, plan, s):
    """OverhangTracker items of the planned cuts (the body Fusion would make)."""
    from vasecore import vasepath as vp
    st = plan.stack
    connect_at = pipeline.expand_to_layers(plan, {li: lp.cuts for li, lp in plan.connect.items()})
    pattern_at = pipeline.expand_to_layers(plan, plan.struct) if plan.struct else {}

    def fps(li):
        return ([('support' if c.kind == 'support' else 'connect', vp.footprint(c)) for c in connect_at.get(li) or ()]
                + [('pattern', vp.footprint(c)) for c in (pattern_at.get(li) or []) + plan.bridges.get(li, [])])
    tr = vp.OverhangTracker(s.line_width)
    tr.solid(vp._material(src.section(st.first_spiral - 1), []))
    for li in st.spiral_layers:
        tr.layer(li, vp._material(src.section(li), [p for _, p in fps(li)]), s.overhang_step(st.dz(li)),
                 src.section(li), fps(li))
    return tr.items


def support_checks():
    """Overhangs picked in the report are held by support ribs: blind slots
    grown in below them at the overhang limit, so no stretch of their wall
    over nothing is longer than 5 mm, and the ribs add no long overhang of
    their own. A hole starting mid-height, a hole widening at 60° and a
    recess in the side growing at 60° (the outer surface, part below it)."""
    from vasecore import report_view, supports
    s = base(line_width=0.45, connect_width=0.1)
    cases = (
        ('hole starting', lambda z: [rect(-15, -15, 15, 15)] + ([circle(0, 0, 6, n=120, cw=True)] if z > 3.0 else []),
         5.0, [3.0]),
        ('hole widening', lambda z: [rect(-15, -15, 15, 15),
                                     circle(0, 0, 3 + max(0.0, z - 2.0) * math.tan(math.radians(60)), n=120, cw=True)],
         4.0, []),
        ('recess in the side growing', lambda z: [[(-15, -15), (15, -15), (15, -5),
                                                   (14 - max(0.0, z - 2.0) * math.tan(math.radians(60)), -5),
                                                   (14 - max(0.0, z - 2.0) * math.tan(math.radians(60)), 5),
                                                   (15, 5), (15, 15), (-15, 15)]], 4.0, []))
    ok = True
    for name, shape, height, events in cases:
        src = SyntheticSource(shape, height, s, events)
        plan = pipeline.plan(src, s)
        ranges = report.overhang_ranges(planned_overhangs(src, plan, s))
        picked = [r for r in ranges if r[3] > 5.0]
        # what the report page sends when these are ticked
        entries, _ = report_view.overhang_entries(picked, {}, plan.stack)
        page = report_view.page('test', [], [], entries, 0.45, 45.0)
        targets = json.loads(re.search(r'const TARGETS = (.*?);', page).group(1))
        ok &= len(targets) == len(entries) and page.count('class="pick"') == len(entries)
        src2 = SyntheticSource(shape, height, s, events)
        plan2 = pipeline.plan(src2, s, supports=list(targets.values()))
        after = report.overhang_ranges(planned_overhangs(src2, plan2, s))
        ribs = {c.id for lp in plan2.connect.values() for c in lp.cuts if c.kind == 'support'}
        longest = max((r[3] for r in after), default=0.0)
        print(f'    {name}: picked {len(picked)} overhang(s) up to {max(r[3] for r in picked):.1f} mm; '
              f'{len(ribs)} ribs; longest left {longest:.1f} mm')
        ok &= bool(picked) and bool(ribs) and longest <= 5.0 and all(n[4] <= 5.0 for n in plan2.support_notes)
        # the log says, for every rib point, that it was placed
        placed = [e for e in plan2.support_log if e[2] == 'placed']
        ok &= bool(placed) and all(e[1] is not None for e in placed)
    # the outside stepping out by 2 mm in one layer: air below, no cut can hold it; the log says so
    step = lambda z: [rect(-15, -15, 15, 15) if z < 2.0 else rect(-17, -17, 17, 17)]
    src = SyntheticSource(step, 4.0, s, [2.0])
    plan = pipeline.plan(src, s)
    ranges = [r for r in report.overhang_ranges(planned_overhangs(src, plan, s)) if r[3] > 5.0]
    entries, _ = report_view.overhang_entries(ranges, {}, plan.stack)
    page = report_view.page('test', [], [], entries, 0.45, 45.0)
    targets = list(json.loads(re.search(r'const TARGETS = (.*?);', page).group(1)).values())
    plan2 = pipeline.plan(SyntheticSource(step, 4.0, s, [2.0]), s, supports=targets)
    codes = {e[2] for e in plan2.support_log if e[1] is not None}
    text = supports.log_text(plan2.support_log, plan2.stack)
    _, rep, sm = report.build(plan2, s, {}, [], {'support_log': 'x.log'})
    held = sum(n[3] for n in plan2.support_notes)
    print(f'    outside stepping out 2 mm: {len(ranges)} overhang(s) picked, {held} ribs, rib points: {sorted(codes)}')
    ok &= bool(ranges) and held == 0 and codes == {'air_below'} and '[air_below]' in text and 'picked' in text
    ok &= 'not held: air below' in rep and sm['support_layer_list'][0][3].get('air_below', 0) > 0
    print(f'[{"PASS" if ok else "FAIL"}] support cuts under picked overhangs: nothing left over 5 mm; '
          f'logged why each rib point was or was not held')
    return bool(ok)


def gap_checks():
    """A slice whose outline has a small piece missing (as Fusion returned on
    two layers of a wing): normal chaining leaves it open, so its holes would
    look like islands; joining the leftover open pieces across the gap
    closes it, while a 0.1 mm slit (two walls 0.1 mm apart) stays as it is."""
    from vasecore.section import chain_polylines
    outer = [(-10, -5), (10, -5), (10, 5), (-10, 5), (-10, -5)]
    broken = [outer[:3], [(10, 5.05), (-10, 5), (-10, -5)]]          # 0.05 mm missing at a corner
    hole = [(0, 0), (0, 2), (2, 2), (2, 0), (0, 0)]
    loops, left = chain_polylines(broken + [hole])
    ok = left >= 1 and len(loops) == 1
    loops, left = chain_polylines(broken + [hole], close_gaps=0.2)
    ok &= left == 0 and len(loops) == 2 and len(Section(loops).islands) == 1
    slit = [[(-10, -5), (-0.05, -5), (-0.05, 3), (0.05, 3), (0.05, -5), (10, -5), (10, 5), (-10, 5), (-10, -5)]]
    loops, left = chain_polylines(slit, close_gaps=0.2)
    ok &= left == 0 and len(loops) == 1 and len(loops[0]) == 8
    print(f'[{"PASS" if ok else "FAIL"}] a slice with a small gap in its outline is closed, slits stay intact')
    return bool(ok)


def roof_checks():
    """Flat cut roofs are always recorded, but a warning only when longer than
    3 mm on a cut wider than two line widths (vase mode does not print the
    ceiling; only the wall crossing the slot's mouth bridges the cut's width)."""
    from vasecore.planner import note_roof
    lw = 0.45
    cases = ((5.0, 0.1, False), (5.0, 0.6, False), (2.0, 1.0, False), (5.0, 1.0, True))
    ok = True
    for length, width, want in cases:
        issues, roofs = set(), []
        note_roof(issues, roofs, length, (0.0, 0.0), width, lw)
        ok &= len(roofs) == 1 and roofs[0][2] == want and (('overhang_exceeded' in issues) == want)
    print(f'[{"PASS" if ok else "FAIL"}] flat cut roofs reported only when long and on wide cuts')
    return bool(ok)


def base(**kw):
    s = Settings(**{**TEST_DEFAULTS, **kw})
    assert not s.validate(), s.validate()
    return s


def main():
    results = [settings_file_checks(), batching_checks(), bambu_checks(), unjoined_checks(), prefer_below_checks(),
               overhang_checks(), support_checks(), gap_checks(), roof_checks()]
    s = base()

    results.append(run_case('plain cylinder', lambda z: [circle(0, 0, 5)], 6.0, s,
                            expect=lambda p, sm, bad: not bad and sm['connecting_slits'] == 0
                            and sm['status'] == report.STATUS_PASS)[0])

    results.append(run_case('one through-hole', lambda z: [circle(0, 0, 5), circle(2, 0, 1.2, cw=True)], 4.0, s,
                            check_layers=[1, 5, 12],
                            expect=lambda p, sm, bad: not bad and sm['connecting_slits'] == 1
                            and len(p.boxes) == 1)[0])

    three = lambda z: [circle(0, 0, 6), circle(-3, 0, 1, cw=True), circle(0, 2.5, 1, cw=True),
                       circle(3, 0, 1, cw=True)]
    results.append(run_case('three holes chained', three, 3.0, s, check_layers=[1, 7],
                            expect=lambda p, sm, bad: not bad and sm['connecting_slits'] == 3
                            and sm['exterior_openings'] == 1)[0])

    islands = lambda z: [circle(-4, 0, 2), circle(4, 0, 2)]
    results.append(run_case('two islands', islands, 2.0, s, check_layers=[2],
                            expect=lambda p, sm, bad: bool(bad) and sm['status'] == report.STATUS_REVIEW
                            and 'island' in sm['problem_ranges'][0][2])[0])

    blind = lambda z: [circle(0, 0, 5)] + ([circle(2, 0, 1.2, cw=True)] if z < 3.0 else [])
    ok, plan, text = run_case('blind hole (the slit ends with the hole)', blind, 6.0, s, events=[3.0],
                              check_layers=[5, 14, 15, 16, 17, 20, 25],
                              expect=lambda p, sm, bad: not bad and sm['connecting_slits'] == 1)
    above = sum(len(plan.connect[li].cuts) for li in plan.planned if plan.stack.mids[li] > 3.0)
    print(f'    cut layers above the hole: {above}')
    results.append(ok and above == 0)

    slant = lambda z: [circle(0, 0, 6), circle(-2 + z * math.tan(math.radians(20)), 0, 1.2, cw=True)]
    results.append(run_case('slanted hole 20deg from Z', slant, 6.0, s, check_layers=[3, 10, 20, 28],
                            expect=lambda p, sm, bad: not bad)[0])

    cone = lambda z: [circle(0, 0, 6 - z * 0.3), circle(1.5, 0, 1.0, cw=True)]
    results.append(run_case('cone with hole', cone, 6.0, s, check_layers=[3, 15, 28],
                            expect=lambda p, sm, bad: not bad)[0])

    g = base(pattern=PATTERN_GRID, grid_spacing=3.0)
    results.append(run_case('grid on cylinder with hole',
                            lambda z: [circle(0, 0, 6), circle(1.5, 1.0, 1.2, cw=True)], 2.0, g,
                            check_layers=[1, 5],
                            expect=lambda p, sm, bad: not bad and sm['structural_cuts'] > 0)[0])

    sp = base(pattern=PATTERN_SPOKES, spoke_spacing_deg=45.0)
    sp.spoke_center = (0.0, 0.0)
    results.append(run_case('spokes on ring',
                            lambda z: [circle(0, 0, 6), circle(0, 0, 2, cw=True)], 2.0, sp,
                            check_layers=[1, 5],
                            expect=lambda p, sm, bad: not bad and sm['structural_cuts'] > 0)[0])

    straight = base(pattern=PATTERN_SPOKES, spoke_spacing_deg=45.0, spoke_twist=TWIST_NONE)
    straight.spoke_center = (0.0, 0.0)
    results.append(run_case('straight spokes on ring (no twist)',
                            lambda z: [circle(0, 0, 6), circle(0, 0, 2, cw=True)], 2.0, straight,
                            check_layers=[1, 5],
                            expect=lambda p, sm, bad: not bad and sm['structural_cuts'] > 0 and p.turn is None
                            and len(p.boxes) <= 2 * sm['structural_cuts'])[0])

    # Twisted spokes: the pattern turns about the axis so the outermost point
    # of the part moves sideways by exactly the overhang step per layer. On a
    # cone the radius shrinks going up, so the turn per layer grows.
    tw = base(pattern=PATTERN_SPOKES, spoke_spacing_deg=45.0)
    tw.spoke_center = (0.0, 0.0)
    cone_r = lambda z: 6.0 - z * 0.5

    def twist_expect(p, sm, bad):
        st, turn = p.stack, p.turn
        steps = [(turn.at(st.mids[i + 1]) - turn.at(st.mids[i]), max(cone_r(st.mids[i]), cone_r(st.mids[i + 1])),
                  tw.overhang_step(st.mids[i + 1] - st.mids[i])) for i in range(st.first_spiral, len(st) - 1)]
        # outermost point moves by the step (polygon radius within 0.5 %)
        at_limit = all(abs(da * R - step) <= 0.005 * step + 1e-9 for da, R, step in steps)
        faster = steps[-1][0] > steps[0][0] * 1.5
        print(f'    spokes turned {math.degrees(turn.total):.1f}°, per layer '
              f'{math.degrees(steps[0][0]):.2f}° at the bottom, {math.degrees(steps[-1][0]):.2f}° at the top')
        return not bad and sm['structural_cuts'] > 0 and at_limit and faster
    results.append(run_case('twisted spokes on cone with hole (outer point at the overhang limit)',
                            lambda z: [circle(0, 0, cone_r(z)), circle(0, 0, 1.2, cw=True)], 6.0, tw,
                            expect=twist_expect)[0])

    # Twisted both ways: from every spoke position one spoke turns each way;
    # they cross the other way's spokes halfway between positions (here after
    # about 13 layers) and must stay continuous through the crossing.
    for w in (0.1, 0.6):
        both = base(pattern=PATTERN_SPOKES, spoke_spacing_deg=30.0, spoke_twist=TWIST_BOTH, struct_width=w)
        both.spoke_center = (0.0, 0.0)

        def both_expect(p, sm, bad):
            spiral = list(p.stack.spiral_layers)
            layers_of = {}
            for li, cuts in p.struct.items():
                for c in cuts:
                    layers_of.setdefault(c.line, set()).add(li)
            cov = [len(layers_of.get(ln.id, ())) / len(spiral) for ln in p.lines]
            signs = {ln.turn.sign for ln in p.lines if ln.id in layers_of}
            crossed = 2 * p.turn.total > math.radians(30.0)
            print(f'    spoke lattice: {len(p.lines)} spokes, layer coverage min {min(cov):.2f}, '
                  f'turned {math.degrees(p.turn.total):.1f}° each way')
            return not bad and signs == {1.0, -1.0} and crossed and min(cov) >= 0.75
        results.append(run_case(f'spoke lattice (twist both ways), {w} mm cuts',
                                lambda z: [circle(0, 0, 10, n=240), circle(0, 0, 2.5, n=64, cw=True)], 4.0, both,
                                expect=both_expect)[0])

    # The user's fuselage (2026-10-01): where the part itself has something the
    # slicer prints differently, the hole must still be connected. The wall
    # path check used to compare absolutely, so no slit ever passed there and
    # the slicer printed the outer contour only.
    def holes_joined(shape_fn, p):
        left = [li for li in p.stack.spiral_layers
                if exact_contours(Section(shape_fn(p.stack.mids[li])), boxes_at(p, li))[1]]
        print(f'    layers with the hole left unconnected: {left[:8]}')
        return not left

    def reasons(sm):
        return {r for rng in sm['problem_ranges'] for r in rng[2]}

    def warned(sm):
        return {r for rng in sm['warning_list'] for r in rng[2]}

    def speck(z):
        # four 0.3 mm specks inside the hole (tips of posts ending there)
        return [rect(-6, -6, 6, 6), rect(-4, -3, 4, 3)[::-1]] + \
            [rect(x - 0.15, y - 0.15, x + 0.15, y + 0.15) for x in (-2.5, 2.5) for y in (-1.5, 1.5)]
    results.append(run_case('hole with specks the slicer drops (still connected)', speck, 2.0, base(),
                            expect=lambda p, sm, bad: holes_joined(speck, p) and not reasons(sm)
                            and 'island' in warned(sm))[0])

    def nub(z):
        # a 3 x 1.6 mm nub on the outside, attached by a 0.3 mm neck
        outer = [(-6, -6), (6, -6), (6, 6), (0.15, 6), (0.15, 6.4), (1.5, 6.4), (1.5, 8), (-1.5, 8),
                 (-1.5, 6.4), (-0.15, 6.4), (-0.15, 6), (-6, 6)]
        return [outer, circle(0, -1, 1.5, cw=True)]
    results.append(run_case('hole beside an outer nub on a thin neck (still connected)', nub, 2.0, base(),
                            expect=lambda p, sm, bad: holes_joined(nub, p) and not bad
                            and reasons(sm) == {'neck'})[0])

    results.append(run_case('square with slot hole',
                            lambda z: [rect(-5, -5, 5, 5), rect(-2, -0.5, 2, 0.5)[::-1]], 2.0, s,
                            check_layers=[3],
                            expect=lambda p, sm, bad: not bad and sm['connecting_slits'] == 1)[0])

    def merging(z):
        # Two holes that grow and merge into one at z = 2.
        if z < 2.0:
            return [circle(0, 0, 6), circle(-1.3, 0, 0.8 + z * 0.2, cw=True), circle(1.3, 0, 0.8 + z * 0.2, cw=True)]
        return [circle(0, 0, 6), rect(-2.3, -1.0, 2.3, 1.0)[::-1]]
    results.append(run_case('two holes merging', merging, 4.0, s, events=[2.0],
                            check_layers=[2, 8, 9, 10, 11, 12, 15],
                            expect=lambda p, sm, bad: not bad)[0])

    late = lambda z: [circle(0, 0, 5)] + ([circle(-2, 1, 1, cw=True)] if z > 2.0 else [])
    results.append(run_case('hole starting mid-height', late, 4.0, s, events=[2.0],
                            check_layers=[5, 8, 9, 10, 11, 12, 18],
                            expect=lambda p, sm, bad: not bad and sm['connecting_slits'] == 1)[0])

    # a hole on one layer only: its connecting cut is on that layer only (no
    # lead-in below, no taper above)
    one = lambda z: [circle(0, 0, 5)] + ([circle(-2, 1, 1, cw=True)] if 2.0 < z < 2.3 else [])
    ok, plan, _ = run_case('hole on a single layer (cut on that layer only)', one, 4.0, s, events=[2.0, 2.3],
                           expect=lambda p, sm, bad: not bad and sm['connecting_slits'] == 1)
    cut_layers = [li for li in plan.planned if plan.connect[li].cuts]
    hole_layers = [li for li in plan.planned if 2.0 < plan.stack.mids[li] < 2.3]
    print(f'    layers with a connecting cut: {cut_layers}, layers with the hole: {hole_layers}')
    results.append(ok and len(hole_layers) == 1 and cut_layers == hole_layers)

    fast = lambda z: [circle(0, 0, 8), circle(-4 + z * math.tan(math.radians(60)), 0, 1.5, cw=True)]
    results.append(run_case('hole moving 60deg from Z (beyond limit)', fast, 4.0, s,
                            check_layers=[3, 10, 18],
                            expect=lambda p, sm, bad: True)[0])

    def plate(z):
        loops = [rect(-10, -10, 10, 10)]
        for i in range(5):
            for j in range(5):
                loops.append(circle(-8 + i * 4, -8 + j * 4, 1.0, n=32, cw=True))
        return loops
    results.append(run_case('perforated plate 5x5', plate, 1.0, s, check_layers=[2],
                            expect=lambda p, sm, bad: not bad and sm['connecting_slits'] == 25
                            and sm['exterior_openings'] >= 1)[0])

    results.append(run_case('grid on cone with hole',
                            lambda z: [circle(0, 0, 7 - z * 0.4), circle(0.5, 0.5, 1.0, cw=True)], 5.0,
                            base(pattern=PATTERN_GRID, grid_spacing=2.5, rotation_deg=30.0),
                            check_layers=[1, 8, 16, 24],
                            expect=lambda p, sm, bad: not bad and sm['structural_cuts'] > 0)[0])

    results.append(run_case('lattice on tall cylinder with hole (timing)',
                            lambda z: [circle(0, 0, 10), circle(3, 2, 1.5, cw=True)], 20.0,
                            base(pattern=PATTERN_GRID, grid_spacing=4.0),
                            check_layers=[1, 30, 60, 99],
                            expect=lambda p, sm, bad: not bad and sm['structural_cuts'] > 0)[0])

    cube_src = SyntheticSource(lambda z: [rect(-10, -10, 10, 10)], 20.0, base(pattern=PATTERN_GRID, grid_spacing=4.0))

    def cube_expect(p, sm, bad):
        cov = lattice_coverage(cube_src, p)
        print('    lattice coverage per wall family:', {k: round(v, 2) for k, v in sorted(cov.items())})
        # Walls along the first direction run (almost) full length; walls
        # along the second are split into cells by the first (ideal ~0.45).
        # 0.6 mm cuts must taper where they end near a face (no flat roof)
        vals = sorted(cov.values())
        return not bad and len(cov) == 4 and vals[0] >= 0.25 and vals[2] >= 0.6
    results.append(run_case('lattice on 20 mm cube (completeness)', lambda z: [rect(-10, -10, 10, 10)], 20.0,
                            base(pattern=PATTERN_GRID, grid_spacing=4.0), check_layers=[1, 25, 50, 75, 99],
                            expect=cube_expect)[0])

    # Pattern cuts extended as connectors instead of separate slits.
    # (may fall back to slits-first when the pattern leaves a hole unreachable)
    results.append(run_case('lattice as connector: cylinder with hole',
                            lambda z: [circle(0, 0, 6), circle(1.5, 1.0, 1.2, cw=True)], 4.0,
                            base(pattern=PATTERN_GRID, grid_spacing=3.0), check_layers=[1, 7, 13, 19],
                            expect=lambda p, sm, bad: not bad and sm['bridges'] > 0)[0])

    def holes9(z):
        loops = [rect(-10, -10, 10, 10)]
        for i in range(3):
            for j in range(3):
                loops.append(circle(-5 + i * 5, -5 + j * 5, 1.2, n=40, cw=True))
        return loops
    results.append(run_case('lattice as connector: plate with 9 holes', holes9, 3.0,
                            base(pattern=PATTERN_GRID, grid_spacing=3.0), check_layers=[1, 7, 13],
                            expect=lambda p, sm, bad: not bad and sm['bridges'] > 0)[0])

    # Cube with a cylindrical pocket from the top: the lattice must not thin
    # out towards the bottom (walls grazing the pocket used to lose their far
    # part, and each such gap widened layer after layer going down).
    pocket_s = base(pattern=PATTERN_GRID, grid_spacing=4.0, bottom_layers=3)
    pocket = lambda z: [rect(-10, -10, 10, 10)] + ([circle(0, 0, 4, cw=True)] if z > 4.0 else [])

    def pocket_expect(p, sm, bad):
        from vasecore import structural as st
        from vasecore.cuts import CutSet
        src_p = SyntheticSource(pocket, 20.0, pocket_s, events=[4.0])
        bbox = src_p.section(p.stack.first_spiral).bbox

        def cov(li):
            sec, z = src_p.section(li), p.stack.mids[li]
            full = sum(t1 - t0 for ln in p.lines for t0, _, t1, _ in
                       st.chords(sec, CutSet(sec.index.cell), ln, st.line_extent(ln, bbox, p.stack.top_z), z))
            return sum(c.length for c in p.struct.get(li, []) if c.line is not None and c.line >= 0) / full
        lower = sum(cov(li) for li in range(5, 30, 4)) / 7
        upper = sum(cov(li) for li in range(65, 95, 4)) / 8
        print(f'    lattice coverage lower third {lower:.2f}, upper third {upper:.2f}')
        return not bad and lower >= 0.8 * upper
    results.append(run_case('lattice on cube with pocket (no thinning downward)', pocket, 20.0, pocket_s,
                            check_layers=[3, 30, 60, 99], events=[4.0], expect=pocket_expect)[0])

    # Thin (0.1 mm) lattice cuts may end with a flat top, so walls stay
    # complete up to the faces while keeping a line width of skin.
    thin_s = base(pattern=PATTERN_GRID, grid_spacing=4.0, struct_width=0.1)
    thin_src = SyntheticSource(lambda z: [rect(-10, -10, 10, 10)], 20.0, thin_s)

    def thin_expect(p, sm, bad):
        cov = lattice_coverage(thin_src, p)
        print('    lattice coverage per wall family (0.1 mm cuts):', {k: round(v, 2) for k, v in sorted(cov.items())})
        vals = sorted(cov.values())
        return not bad and len(cov) == 4 and vals[2] >= 0.85
    results.append(run_case('thin lattice on 20 mm cube (flat ends allowed)', lambda z: [rect(-10, -10, 10, 10)],
                            20.0, thin_s, check_layers=[1, 23, 24, 50, 99], expect=thin_expect)[0])

    # The user's block_test part: 30 mm cube, 10 mm tall, through-hole, 0.1 mm
    # lattice cuts along Y, spacing 10, line width 0.45, 3 bottom layers.
    user_s = base(pattern=PATTERN_GRID, grid_spacing=10.0, struct_width=0.1, line_width=0.45, bottom_layers=3)
    user_s.lattice_dir = (0.0, 1.0)
    results.append(run_case('user block_test (outer skin kept)',
                            lambda z: [rect(-15, -15, 15, 15), circle(0, 0, 5.6, n=64, cw=True)], 10.0, user_s,
                            check_layers=[3, 10, 20, 23, 24, 25, 30, 40, 49],
                            expect=lambda p, sm, bad: not bad)[0])

    # The user's block_test v9: lattice in both directions. Pattern cuts meet
    # the round hole at an angle; both walls must open into it.
    v9 = base(pattern=PATTERN_GRID, grid_spacing=10.0, struct_width=0.1, line_width=0.45, bottom_layers=3)
    results.append(run_case('user block_test v9 (both walls open into the hole)',
                            lambda z: [rect(-15, -15, 16, 15), circle(0, 0, 5.1, n=72, cw=True)], 10.0, v9,
                            check_layers=list(range(3, 50, 2)), expect=lambda p, sm, bad: not bad)[0])

    # Walls along a face direction run almost full length. At 30° to the faces
    # a wall's square tip would have to follow a face faster than the overhang
    # limit allows, so part of each wall is lost (a limit of square cut ends).
    for ldir, name, need in (((0.0, 1.0), 'Y', 0.6),
                             ((math.cos(math.radians(30)), math.sin(math.radians(30))), '30deg', 0.15)):
        s1 = base(pattern=PATTERN_GRID, grid_spacing=4.0)
        s1.lattice_dir = ldir
        want = round(math.atan2(ldir[1], ldir[0]) % math.pi, 6)

        def one_dir_expect(p, sm, bad, s1=s1, want=want, need=need):
            src1 = SyntheticSource(lambda z: [rect(-10, -10, 10, 10)], 20.0, s1)
            cov = lattice_coverage(src1, p)
            print('    lattice coverage per wall family:', {k: round(v, 2) for k, v in sorted(cov.items())})
            return (not bad and len(cov) == 2 and all(k[0] == want for k in cov)
                    and min(cov.values()) >= need)
        results.append(run_case(f'lattice on cube, one direction ({name})', lambda z: [rect(-10, -10, 10, 10)],
                                20.0, s1, check_layers=[1, 33, 66, 99], expect=one_dir_expect)[0])

    # The user's wing (2026-10-01): 0.1 mm lattice cuts along Y sweep across a
    # round leading edge. Where a wall passes just inside the nose, the whole
    # line through the part is short and every point of it lies within a line
    # width of the surface: the slot fitted inside its junction exemption and
    # the slicer dropped the skin between slot and nose (outer wall missing).
    def ellipse(a, b, n=240):
        return [(a * math.cos(2 * math.pi * k / n), b * math.sin(2 * math.pi * k / n)) for k in range(n)]
    wing_s = base(pattern=PATTERN_GRID, grid_spacing=30.0, struct_width=0.1, line_width=0.45)
    wing_s.lattice_dir = (0.0, 1.0)
    results.append(run_case('user wing: lattice sweeping across a round leading edge (skin kept)',
                            lambda z: [ellipse(29.5, 8.0), circle(5, 0, 3, n=64, cw=True)], 6.0, wing_s,
                            expect=lambda p, sm, bad: not bad and sm['structural_cuts'] > 0)[0])

    print(f'\n{sum(results)}/{len(results)} cases passed')
    return 0 if all(results) else 1


if __name__ == '__main__':
    sys.exit(main())
