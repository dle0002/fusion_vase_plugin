"""What a single-wall (vase) slicer does with a layer: exact polygon check.

The slicer prints one wall along the layer's outline inset by half a line
width (sharp, mitred corners). The spiral is continuous only if that inset is
a single loop. Material narrower than a line width disappears in the inset,
so a thin neck splits the wall path even though the CAD outline is one loop.

Uses pyclipper (Clipper, the polygon library slicers use). It is bundled in
lib/vendor for Fusion's Python; if it cannot be imported the check reports
itself unavailable instead of failing.
"""
import os
import sys

from . import geom

_VENDOR = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), 'lib', 'vendor')
if os.path.isdir(_VENDOR) and _VENDOR not in sys.path:
    sys.path.append(_VENDOR)
try:
    import pyclipper
except ImportError:   # pragma: no cover - depends on the host Python
    pyclipper = None

SCALE = 1e6
MITER_LIMIT = 3.0


def available():
    return pyclipper is not None


def _ints(pts):
    return [(int(round(x * SCALE)), int(round(y * SCALE))) for x, y in pts]


def footprint(cut):
    """Rectangle a cut removes in its layer, including its end extensions."""
    d = cut.dir
    a = geom.sub(cut.a, geom.mul(d, cut.ext_a))
    b = cut.b if cut.b_is_tip else geom.add(cut.b, geom.mul(d, cut.ext_b))
    return geom.rect_corners(a, b, cut.width)


def _material(sec, polygons):
    c = pyclipper.Pyclipper()
    c.AddPaths([_ints(lp.pts) for lp in sec.loops], pyclipper.PT_SUBJECT, True)
    if polygons:
        c.AddPaths([_ints(p) for p in polygons], pyclipper.PT_CLIP, True)
        return c.Execute(pyclipper.CT_DIFFERENCE, pyclipper.PFT_EVENODD, pyclipper.PFT_NONZERO)
    return c.Execute(pyclipper.CT_UNION, pyclipper.PFT_EVENODD, pyclipper.PFT_EVENODD)


def _counts(paths):
    outer = sum(1 for p in paths if pyclipper.Orientation(p))
    return outer, len(paths) - outer


# only numerical noise is ignored: even a small pocket (e.g. 0.05 x 0.1 mm of
# inset) would be a separate little wall loop for the slicer
_MIN_INSET_AREA = (0.01 * SCALE) ** 2


def _significant(paths):
    return [p for p in paths if abs(pyclipper.Area(p)) > _MIN_INSET_AREA]


def _inset(mat, line_width):
    """The slicer's wall path region: the material inset by half a line width."""
    o = pyclipper.PyclipperOffset(miter_limit=MITER_LIMIT)
    o.AddPaths(mat, pyclipper.JT_MITER, pyclipper.ET_CLOSEDPOLYGON)
    return _significant(o.Execute(-0.5 * line_width * SCALE))


def analyse(sec, polygons, line_width):
    """(material (outers, holes), wall path (outers, holes)) for a layer.

    polygons: cut footprints (lists of points) removed from the section.
    """
    mat = _material(sec, polygons)
    return _counts(mat), _counts(_inset(mat, line_width))


class WallState:
    """Material and slicer wall path of one layer with the cuts accepted so
    far, kept up to date cut by cut.

    Insetting (material minus a cut) equals insetting the material, minus
    the cut grown by half a line width (erosion of a difference). A candidate
    cut is therefore checked with polygon differences instead of insetting
    the whole layer again, which was most of the planning time. The material
    itself is recomputed from the section (cheap), so where a cut only
    touches a hole at a point its loop count matches analyse() exactly.

    Cuts are placed exactly a line width from boundaries, so the inset often
    touches itself with zero width there, and the quick trial can read such a
    touch as joined where insetting the whole layer keeps it apart. It only
    errs that way (it sees a split that is not there), so check() accepts on
    the quick trial and confirms a rejection with the full inset: decisions
    are the same as with analyse().
    """

    def __init__(self, sec, polygons, line_width):
        self.sec = sec
        self.half = 0.5 * line_width
        self.polygons = list(polygons)
        mat = _material(sec, self.polygons)
        self.inset = _inset(mat, line_width)
        self.counts = (_counts(mat), _counts(self.inset))

    def trial(self, new_polygons):
        """(material, wall path) counts with `new_polygons` added, and the
        state to commit if they are kept."""
        polygons = self.polygons + list(new_polygons)
        o = pyclipper.PyclipperOffset(miter_limit=MITER_LIMIT)
        o.AddPaths([_ints(p) for p in new_polygons], pyclipper.JT_MITER, pyclipper.ET_CLOSEDPOLYGON)
        grown = o.Execute(self.half * SCALE)
        inset = _significant(_clip(self.inset, grown, pyclipper.CT_DIFFERENCE))
        counts = (_counts(_material(self.sec, polygons)), _counts(inset))
        return counts, (polygons, inset, counts)

    def full_trial(self, new_polygons):
        """Like trial(), insetting the whole layer (as analyse() does)."""
        polygons = self.polygons + list(new_polygons)
        mat = _material(self.sec, polygons)
        inset = _inset(mat, 2.0 * self.half)
        counts = (_counts(mat), _counts(inset))
        return counts, (polygons, inset, counts)

    def check(self, new_polygons, accept):
        """(accepted, counts, state to commit) for `new_polygons`; accept is
        called with the (material, wall path) counts. A rejection by the
        quick trial is confirmed with the full inset (see the class notes)."""
        counts, state = self.trial(new_polygons)
        if accept(counts):
            return True, counts, state
        counts, state = self.full_trial(new_polygons)
        return accept(counts), counts, state

    def commit(self, state):
        self.polygons, self.inset, self.counts = state

    def add(self, new_polygons):
        self.commit(self.trial(new_polygons)[1])


def adds_split(sec, polygons, new_polygons, line_width, state=None):
    """True when adding `new_polygons` to the cuts `polygons` takes the
    slicer's wall path further from the material (see no_new_split).
    state: a WallState of the layer with `polygons`, if one is at hand."""
    if pyclipper is None or sec.is_empty:
        return False
    if state is None:
        state = WallState(sec, polygons, line_width)
    mat0, wall0 = state.counts
    ok = state.check(new_polygons, lambda c: no_new_split(c[0], c[1], mat0, wall0))[0]
    return not ok


def splits(sec, polygons, line_width):
    """True when the slicer's wall path does not follow the material outline
    one to one (a neck thinner than a line width splits a region, or joins two
    loops)."""
    if pyclipper is None or sec.is_empty:
        return False
    mat, wall = analyse(sec, polygons, line_width)
    return mat != wall


def no_new_split(mat, wall, mat_before, wall_before):
    """True when a cut leaves the slicer's view no further from the material
    than before: per count (outer loops, holes), the mismatch wall - mat after
    the cut lies between 0 and the mismatch before it.

    Compared with the layer before the cut, not in absolute terms: where the
    part itself already has something the slicer prints differently (a neck
    thinner than a line width, a speck it drops), material and wall path never
    match, yet a slit joining a hole (one hole fewer in both) adds no split of
    its own. A cut that brings the material in line with the slicer (a slit
    across a neck between two holes the slicer already sees as one) is fine
    too. When the layer before matched, this is the same as wall == mat."""
    for m1, m0 in zip((wall[0] - mat[0], wall[1] - mat[1]), (wall_before[0] - mat_before[0],
                                                              wall_before[1] - mat_before[1])):
        if not min(0, m0) <= m1 <= max(0, m0):
            return False
    return True


def keeps_topology(sec, polygons, new_polygon, base, line_width, wall_base=None, state=None):
    """For a dead-end cut: adding `new_polygon` must leave the material's
    loops unchanged (`base` = material counts without it: no new piece, no
    new hole) and add no split to the slicer's wall path (`wall_base` = wall
    path counts without it, see no_new_split; None: it must follow the
    material one to one). state: the layer's WallState with `polygons`
    (faster, same result). Returns (ok, material counts with the new cut)."""
    if pyclipper is None or sec.is_empty:
        return True, base
    def accept(counts):
        mat, wall = counts
        return mat == base and (wall == mat if wall_base is None else no_new_split(mat, wall, base, wall_base))
    if state is not None:
        ok, (mat, _), _ = state.check([new_polygon], accept)
        return ok, mat
    counts = analyse(sec, polygons + [new_polygon], line_width)
    return accept(counts), counts[0]


# ----- lost skin ---------------------------------------------------------------
#
# Material thinner than a line width cannot hold the wall, so the slicer drops
# it. A cut running closer than that along one of the part's own surfaces
# (for example a lattice wall sweeping past a round leading edge) leaves such
# a strip, and the part's outer wall is missing there. Junction corner wedges
# drop only short spots and are allowed.

SKIN_LIMIT = 0.75     # mm, longest strip of skin a cut may make the slicer drop (a junction
                      # steeper than about 28° loses less at its corner wedge)
OPEN_FACTOR = 0.9     # material narrower than 0.9 line width counts as dropped (pixel-free margin
                      # for strips cut to exactly one line width)
ARC_TOL = 0.002       # mm, arc tolerance of the round offsets
_ERODE = 0.03         # mm, dropped pieces are shrunk by this before measuring: hairline
                      # offset noise along curved faces and the cusp the opening rounds off
                      # a cut's mouth corner vanish, real strips keep their length
_CRUMB = 0.01         # mm, pieces thinner than this on average are numerical noise
_DIRS = [(1.0, 0.0), (0.7071068, 0.7071068), (0.0, 1.0), (-0.7071068, 0.7071068)]


def _offset(paths, delta_mm):
    o = pyclipper.PyclipperOffset(arc_tolerance=ARC_TOL * SCALE)
    o.AddPaths(paths, pyclipper.JT_ROUND, pyclipper.ET_CLOSEDPOLYGON)
    return o.Execute(delta_mm * SCALE)


def _clip(subject, clip, op):
    if not subject:
        return []
    if not clip:
        return subject if op != pyclipper.CT_INTERSECTION else []
    c = pyclipper.Pyclipper()
    c.AddPaths(subject, pyclipper.PT_SUBJECT, True)
    c.AddPaths(clip, pyclipper.PT_CLIP, True)
    return c.Execute(op, pyclipper.PFT_NONZERO, pyclipper.PFT_NONZERO)


def _dropped(mat, line_width):
    """Material a single wall of `line_width` cannot cover (morphological opening)."""
    r = 0.5 * OPEN_FACTOR * line_width
    opened = _offset(_offset(mat, -r), r)
    return _clip(mat, opened, pyclipper.CT_DIFFERENCE)


def _longest(paths):
    """Longest extent (mm) of the pieces, ignoring numerical crumbs."""
    best = 0.0
    for p in paths:
        if len(p) < 3:
            continue
        ext = max(max(dx * x + dy * y for x, y in p) - min(dx * x + dy * y for x, y in p)
                  for dx, dy in _DIRS) / SCALE
        area = abs(pyclipper.Area(p)) / (SCALE * SCALE)
        if ext > 0.0 and area / ext > _CRUMB:
            best = max(best, ext)
    return best


def _skin_ref(sec, line_width):
    """(material, skin band, material the slicer already drops) of the uncut
    section, cached on the section. The band is the part's skin: material
    within one line width of its own surfaces."""
    ref = getattr(sec, '_skin_ref', None)
    if ref is None or ref[0] != line_width:
        base = _material(sec, [])
        band = _clip(base, _offset(base, -line_width), pyclipper.CT_DIFFERENCE)
        ref = (line_width, base, band, _dropped(base, line_width))
        sec._skin_ref = ref
    return ref[1], ref[2], ref[3]


def _skin_lost(band, dropped_src, mat, line_width, near=None):
    """Longest lost strip; with `near` (paths), only strips touching it count."""
    new = _clip(_dropped(mat, line_width), dropped_src, pyclipper.CT_DIFFERENCE)
    lost = _clip(new, band, pyclipper.CT_INTERSECTION)
    pieces = _offset(lost, -_ERODE) if lost else []
    if near is not None:
        pieces = [p for p in pieces if _clip([p], near, pyclipper.CT_INTERSECTION)]
    return _longest(pieces)


def skin_lost(sec, polygons, line_width, near=None):
    """Longest strip (mm) of the part's skin the slicer drops once the cut
    footprints `polygons` are removed from the section. Material that is
    already too thin in the section itself is not counted. Measured on all
    cuts together: two cuts that are fine alone (e.g. crossing walls meeting
    a round hole at a shallow angle) can together drop a longer strip.
    near: only strips touching these polygons count."""
    if pyclipper is None or sec.is_empty:
        return 0.0
    base, band, dropped = _skin_ref(sec, line_width)
    near_paths = _offset([_ints(p) for p in near], line_width) if near else None
    return _skin_lost(band, dropped, _clip(base, [_ints(p) for p in polygons], pyclipper.CT_DIFFERENCE),
                      line_width, near_paths)


def loses_skin(sec, polygons, new_polygons, line_width):
    """True when adding `new_polygons` to the cuts `polygons` makes the
    slicer drop more than SKIN_LIMIT of the part's skin in one strip next to
    the new cut (strips elsewhere are not this cut's doing).

    Evaluated in a window around the new cut: the opening only looks one line
    width around, so clipping changes the result only near the window's edge,
    and a strip touching the cut that reaches that far is too long anyway."""
    if pyclipper is None or sec.is_empty or not new_polygons:
        return False
    base, band, dropped = _skin_ref(sec, line_width)
    m = SKIN_LIMIT + 3.0 * line_width
    xs = [p[0] for poly in new_polygons for p in poly]
    ys = [p[1] for poly in new_polygons for p in poly]
    x0, y0, x1, y1 = min(xs) - m, min(ys) - m, max(xs) + m, max(ys) + m
    win = [_ints([(x0, y0), (x1, y0), (x1, y1), (x0, y1)])]
    cuts = [_ints(poly) for poly in list(polygons) + list(new_polygons)
            if max(p[0] for p in poly) >= x0 and min(p[0] for p in poly) <= x1
            and max(p[1] for p in poly) >= y0 and min(p[1] for p in poly) <= y1]
    mat = _clip(_clip(base, win, pyclipper.CT_INTERSECTION), cuts, pyclipper.CT_DIFFERENCE)
    near = _offset([_ints(p) for p in new_polygons], line_width)
    lost = _skin_lost(_clip(band, win, pyclipper.CT_INTERSECTION), _clip(dropped, win, pyclipper.CT_INTERSECTION),
                      mat, line_width, near)
    return lost > SKIN_LIMIT


def layer_material(sec):
    """Material of a section (Clipper paths)."""
    return _material(sec, []) if pyclipper is not None and not sec.is_empty else []


VIEW_STEP = 0.03       # mm: points kept for pictures are at least this far apart


def _mm_paths(paths, closed=True):
    """Clipper paths -> lists of (x, y) mm, thinned to VIEW_STEP; closed paths repeat their start."""
    out = []
    for p in paths:
        pts = []
        for x, y in p:
            q = (round(x / SCALE, 3), round(y / SCALE, 3))
            if not pts or (q[0] - pts[-1][0]) ** 2 + (q[1] - pts[-1][1]) ** 2 >= VIEW_STEP ** 2:
                pts.append(q)
        if closed and len(pts) > 2:
            pts.append(pts[0])
        if len(pts) > 1:
            out.append(pts)
    return out


# ----- overhangs ---------------------------------------------------------------
#
# In vase mode only the wall is printed: a band one line width wide along the
# outline, never the inside. A wall is held up by the wall printed one layer
# below (or by the solid bottom layers), not by modelled material that is never
# printed: where a hole or pocket begins, or a surface leans out faster than
# the overhang limit, the new wall is printed over nothing.

OVERHANG_TOLERANCE = 0.05   # mm beyond the overhang step: absorbs walls that move exactly at
                            # the limit (45° lattice walls) and slicing noise; the overhang
                            # angle setting itself says how far a wall may move per layer
OVERHANG_BRIDGE = 5.0       # mm: a wall over nothing up to this long bridges fine


def wall_band(mat, line_width):
    """What the vase wall prints in a layer: the material minus its inset by
    one line width (all of it where the material is narrower than two)."""
    o = pyclipper.PyclipperOffset(miter_limit=MITER_LIMIT)
    o.AddPaths(mat, pyclipper.JT_MITER, pyclipper.ET_CLOSEDPOLYGON)
    return _clip(mat, o.Execute(-line_width * SCALE), pyclipper.CT_DIFFERENCE)


def unsupported(band, support, step, line_width):
    """Pieces of `band` (a layer's wall) with nothing printed below: outside
    `support` (the wall below, or a solid layer) grown by `step` (the
    sideways move the overhang limit allows over one layer) plus
    OVERHANG_TOLERANCE. Pieces shorter than a line width are ignored. Returns [(length mm, area mm2, points)],
    points: a few (x, y) on the piece (a ring's centre is not on it)."""
    if pyclipper is None or not band:
        return []
    return [piece[:3] for piece in _pieces(_unsupported_region(band, support, step), line_width)]


def _unsupported_region(band, support, step):
    reach = step + OVERHANG_TOLERANCE
    return _clip(band, _offset(support, reach), pyclipper.CT_DIFFERENCE) if support else band


def _pieces(new, line_width):
    paths = _offset(new, -_ERODE) if new else []
    outers = [p for p in paths if len(p) >= 3 and pyclipper.Orientation(p)]
    holes = [p for p in paths if len(p) >= 3 and not pyclipper.Orientation(p)]
    out = []
    for p in outers:
        ext = max(max(dx * x + dy * y for x, y in p) - min(dx * x + dy * y for x, y in p)
                  for dx, dy in _DIRS) / SCALE + 2.0 * _ERODE
        # a piece's holes (e.g. the inside of a ring) lie inside it
        area = (pyclipper.Area(p) + sum(pyclipper.Area(h) for h in holes
                                        if pyclipper.PointInPolygon(h[0], p) == 1)) / (SCALE * SCALE)
        if ext < line_width or area / ext < _CRUMB:
            continue
        step_i = max(1, len(p) // 8)
        out.append((ext, area, [(q[0] / SCALE, q[1] / SCALE) for q in p[::step_i]], p))
    return out


MAX_VIEWS = 400        # layers whose toolpath is kept for pictures of the overhangs


def _toolpath(mat, line_width):
    """The vase wall's centre line: the material inset by half a line width."""
    return _inset(mat, line_width) if mat else []


def _open_clip(lines, region):
    """Parts of the closed loops `lines` (Clipper paths) inside `region`, as open polylines."""
    if not lines or not region:
        return []
    c = pyclipper.Pyclipper()
    c.AddPaths([list(p) + [p[0]] for p in lines], pyclipper.PT_SUBJECT, False)
    c.AddPaths(region, pyclipper.PT_CLIP, True)
    tree = c.Execute2(pyclipper.CT_INTERSECTION, pyclipper.PFT_NONZERO, pyclipper.PFT_NONZERO)
    return pyclipper.OpenPathsFromPolyTree(tree)


def layer_view(mat, line_width):
    """Drawing of a layer for the report page, in mm: 'outline' the part's
    outline, 'loops' each loop of the slicer's wall path (one polyline per
    loop; more than one means the slicer prints extra loops here)."""
    return {'outline': _mm_paths(mat), 'loops': _mm_paths(_toolpath(mat, line_width))}


KIND_FEATURE = 'internal feature'     # wall of a hole or pocket of the part itself
KIND_SLIT = 'connecting cut'          # wall of a connecting cut where it starts
KIND_PATTERN = 'pattern cut'          # wall of a lattice / spoke cut (or its connector)
KIND_OUTER = 'outer surface'
KIND_SUPPORT = 'support cut'          # wall of a support rib (supports.py) where it starts
PATTERN_NEAR_HOLE = 2.0   # mm: pattern-cut overhangs this close to a hole are not reported (they
                          # happen all the time where lattice cuts meet holes and print fine)
CAUSE_REACH = 1.5         # line widths: an overhang this close to a cut (or a loop) belongs to it
_NEW_SLOT = 'new slot'    # (not reported) along a pattern slot that is not there on the layer below
_NEW_SLOT_AREA = 1e-3     # mm2: smaller differences between the slots of two layers are numerical noise


class OverhangTracker:
    """Walks the layers bottom-up and collects walls printed over nothing.

    solid(mat) for the last solid bottom layer, then layer() for every
    spiral layer in order. items: [(layer, kind, length mm, area mm2, (x, y))],
    kind one of KIND_FEATURE, KIND_SLIT, KIND_PATTERN, KIND_OUTER; (x, y) is a
    point on the piece. A layer's unsupported wall is split by cause first:
    what lies along a connecting cut, along a pattern cut, and the rest (a
    hole of the part or its outside), so a slit starting together with its
    hole is reported on its own. Not reported: pattern-cut pieces within
    PATTERN_NEAR_HOLE of a hole, and those along a pattern slot that is new
    on the layer (it starts there or grows longer at once, so its walls run
    from the wall it starts at over the unprinted inside; these print fine).
    A slot moving sideways within the overhang step is not new.

    views: {layer: drawing data} for (up to MAX_VIEWS) layers with overhangs,
    in mm: 'path' the toolpath (wall centre line), 'below' the toolpath of the
    layer below, 'red' the parts of the toolpath next to nothing printed
    below, 'region' the unsupported part of the wall."""

    def __init__(self, line_width):
        self.lw = line_width
        self.support = None
        self.below = None      # material of the layer below (for its toolpath)
        self.items = []
        self.views = {}
        self.slots = []        # pattern cuts of the layer below (Clipper paths)

    def solid(self, mat):
        self.support = mat
        self.below = mat
        self.slots = []

    def layer(self, li, mat, step, src_sec=None, cuts=()):
        """cuts: [('connect', 'support' or 'pattern', footprint polygon in mm)],
        the planned cuts of this layer, to tell what an overhang belongs to."""
        band = wall_band(mat, self.lw) if mat else []
        slots = [p if pyclipper.Orientation(p) else p[::-1] for p in (_ints(p) for ck, p in cuts if ck == 'pattern')]
        if self.support is not None:
            region = _unsupported_region(band, self.support, step) if band else []
            # pattern slots not there on the layer below (within the overhang step)
            new = _clip(slots, _offset(self.slots, step + OVERHANG_TOLERANCE), pyclipper.CT_DIFFERENCE) \
                if slots and region else []
            new = [p for p in new if abs(pyclipper.Area(p)) > _NEW_SLOT_AREA * SCALE * SCALE]
            pieces = []
            for cause, part in self._by_cause(region, cuts, new):
                if cause == _NEW_SLOT:
                    continue
                for length, area, pts, path in _pieces(part, self.lw):
                    kind = cause or self._kind(src_sec, pts)
                    if kind == KIND_PATTERN and self._near_hole(src_sec, pts, PATTERN_NEAR_HOLE):
                        continue
                    pieces.append(path)
                    self.items.append((li, kind, length, area, pts[0]))
            if pieces and len(self.views) < MAX_VIEWS:
                # draw only what is reported (the pieces grown back to size)
                region = _clip(region, _offset(pieces, 2.0 * _ERODE), pyclipper.CT_INTERSECTION)
                path = _toolpath(mat, self.lw)
                # the toolpath runs half a line inside the wall band: widen the
                # region by that much to find the stretch of line that hangs out
                red = _open_clip(path, _offset(region, 0.5 * self.lw))
                self.views[li] = {'path': _mm_paths(path), 'below': _mm_paths(_toolpath(self.below, self.lw)),
                                  'red': _mm_paths(red, closed=False), 'region': _mm_paths(region)}
        self.support = band
        self.below = mat
        self.slots = slots

    def _by_cause(self, region, cuts, new=()):
        """`region` split by what it lies along: [(KIND_SLIT, paths) within
        CAUSE_REACH line widths of a connecting cut, (_NEW_SLOT, paths) of the
        new part of a pattern slot (`new`, Clipper paths), (KIND_PATTERN,
        paths) of another pattern cut, (None, the rest)]."""
        if not region:
            return []
        out, rest = [], region
        for polys, kind in (([_ints(p) for ck, p in cuts if ck == 'connect'], KIND_SLIT),
                            ([_ints(p) for ck, p in cuts if ck == 'support'], KIND_SUPPORT), (list(new), _NEW_SLOT),
                            ([_ints(p) for ck, p in cuts if ck == 'pattern'], KIND_PATTERN)):
            if not polys or not rest:
                continue
            zone = _offset([p if pyclipper.Orientation(p) else p[::-1] for p in polys], CAUSE_REACH * self.lw)
            out.append((kind, _clip(rest, zone, pyclipper.CT_INTERSECTION)))
            rest = _clip(rest, zone, pyclipper.CT_DIFFERENCE)
        out.append((None, rest))
        return out

    def _kind(self, sec, pts):
        """What most of a piece off the cuts lies along: a hole of the part or its outside."""
        if sec is None or sec.is_empty:
            return KIND_FEATURE
        reach = CAUSE_REACH * self.lw
        outer = sum(1 for c in pts
                    if not any(sec.nearest_boundary(c, loop_id=h, max_radius=reach) is not None
                               for isl in sec.islands for h in isl.holes)
                    and any(sec.nearest_boundary(c, loop_id=isl.outer, max_radius=reach) is not None
                            for isl in sec.islands))
        return KIND_OUTER if 2 * outer > len(pts) else KIND_FEATURE

    @staticmethod
    def _near_hole(sec, pts, distance):
        if sec is None or sec.is_empty:
            return False
        return any(sec.nearest_boundary(c, loop_id=h, max_radius=distance) is not None
                   for c in pts for isl in sec.islands for h in isl.holes)


def material_counts(sec, polygons):
    if pyclipper is None or sec.is_empty:
        return None
    return _counts(_material(sec, polygons))


def wall_loops(sec, polygons, line_width):
    """Number of loops of the wall path (1 = continuous spiral), or None."""
    if pyclipper is None or sec.is_empty:
        return None
    _, wall = analyse(sec, polygons, line_width)
    return wall[0] + wall[1]
