"""Optional structural cuts (grid lines or radial spokes) as dead-end slots."""
import math

from . import geom
from .cuts import (Cut, CutSet, rect_clear, overshoot_into_void, junction_exempt, touching_cuts, roof_ok,
                   roof_unsupported)
from . import vasepath
from .params import PATTERN_GRID, PATTERN_SPOKES, LATTICE_TILT_DEG, TWIST_BOTH
from .planner import ISSUE_NARROW, ISSUE_OVERHANG, ISSUE_SKIN, note_roof
from .section import TOL

OPEN = ('O', None, None)
REASON_SHORT = 'too_short'
REASON_WALL_PATH = 'wall_path_split'
REASON_SKIN = ISSUE_SKIN
PATH_MARGIN = 0.1        # mm, a cut shortened for the wall path stays this far from the limit
TAIL_MIN = 0.05          # mm, shortest tapered slot end that is still cut
FILLER_LINE = -1         # `line` of the cut that fills the strip below a lattice crossing
JUNCTION_MARGIN = 1.1    # extra corner-wedge exemption for curved boundaries


class PatternLine:
    """A pattern line in the slice plane; for tilted walls it moves with z.

    origin is the line's point at z = 0; `shear` is its sideways movement per
    mm of height (zero for vertical walls). A twisted spoke keeps its origin
    and turns about it instead: its direction at height z is `dir` turned by
    turn.at(z) radians.
    """
    __slots__ = ('id', 'origin', 'dir', 'ray', 'shear', 'turn')

    def __init__(self, lid, origin, direction, ray, shear=(0.0, 0.0), turn=None):
        self.id = lid
        self.origin = origin
        self.dir = direction
        self.ray = ray
        self.shear = shear
        self.turn = turn

    @property
    def moving(self):
        return self.shear != (0.0, 0.0) or self.turn is not None

    def origin_at(self, z):
        return (self.origin[0] + self.shear[0] * z, self.origin[1] + self.shear[1] * z)

    def dir_at(self, z):
        if self.turn is None:
            return self.dir
        a = self.turn.at(z)
        c, s = math.cos(a), math.sin(a)
        return (self.dir[0] * c - self.dir[1] * s, self.dir[0] * s + self.dir[1] * c)

    def at(self, t, z=0.0):
        o = self.origin_at(z)
        d = self.dir_at(z)
        return (o[0] + d[0] * t, o[1] + d[1] * t)

    def offset(self, off, z):
        """The same line moved sideways by `off` (in its direction at height z)."""
        n = geom.perp(self.dir_at(z))
        if self.turn is None:
            return PatternLine(self.id, geom.add(self.origin, geom.mul(n, off)), self.dir, self.ray, self.shear)
        # A turning line turns about its origin: shift it as a straight line
        # frozen at height z, valid for queries at that height only.
        return PatternLine(self.id, geom.add(self.origin_at(z), geom.mul(n, off)), self.dir_at(z), self.ray)

    def misses(self, bbox, z):
        """True when the line at height z does not cross the bbox."""
        o = self.origin_at(z)
        n = geom.perp(self.dir_at(z))
        offs = [geom.dot(geom.sub(c, o), n) for c in _corners(bbox)]
        return min(offs) > TOL or max(offs) < -TOL


MAX_TURN_PER_LAYER = math.radians(5.0)   # twisted spokes: cap where the part is tiny


class SpokeTurn:
    """How far twisted spokes have turned about their axis at each height.

    Between two layers the pattern turns by dz * tan(overhang) / R, where R is
    the outermost radius of material (from the axis) in either layer: the
    outermost point of every spoke then moves sideways by exactly the overhang
    step, and points further in by less, so no cut wall leans more than the
    overhang limit. Spokes turn faster where the part is narrow and slower
    where it is wide. The angle is interpolated linearly between layer mids.
    """

    def __init__(self, mids, angles, sign=1.0):
        self.mids = list(mids)
        self.angles = list(angles)
        self.sign = sign

    def at(self, z):
        m, a = self.mids, self.angles
        if not m:
            return 0.0
        if z <= m[0]:
            return self.sign * a[0]
        if z >= m[-1]:
            return self.sign * a[-1]
        lo, hi = 0, len(m) - 1
        while hi - lo > 1:
            mid = (lo + hi) // 2
            if m[mid] <= z:
                lo = mid
            else:
                hi = mid
        f = (z - m[lo]) / (m[hi] - m[lo])
        return self.sign * (a[lo] + (a[hi] - a[lo]) * f)

    def reversed(self):
        """The same turn the other way round."""
        return SpokeTurn(self.mids, self.angles, -self.sign)

    @property
    def total(self):
        """Total turn (radians) from the first to the last layer."""
        return self.angles[-1] - self.angles[0] if self.angles else 0.0


def spoke_turn(stack, get_section, center, settings):
    """SpokeTurn for the spiral layers of `stack` (no turn below them)."""
    def radius(li):
        sec = get_section(li)
        return max((math.hypot(p[0] - center[0], p[1] - center[1]) for lp in sec.loops for p in lp.pts),
                   default=0.0)
    first = stack.first_spiral
    mids = [stack.mids[i] for i in range(first, len(stack))]
    angles = [0.0]
    r_prev = radius(first) if mids else 0.0
    for i in range(first + 1, len(stack)):
        r = radius(i)
        R = max(r, r_prev)
        step = settings.overhang_step(stack.mids[i] - stack.mids[i - 1])
        angles.append(angles[-1] + (min(MAX_TURN_PER_LAYER, step / R) if R > TOL else MAX_TURN_PER_LAYER))
        r_prev = r
    return SpokeTurn(mids, angles)


def _dir_key(line):
    """Lines with the same in-layer direction share a key."""
    ang = math.atan2(line.dir[1], line.dir[0]) % math.pi
    return round(ang, 6)


def _corners(bbox):
    return [(bbox[0], bbox[1]), (bbox[2], bbox[1]), (bbox[2], bbox[3]), (bbox[0], bbox[3])]


def make_lines(settings, bbox, center, height=0.0, turn=None):
    """Pattern lines covering bbox (xmin, ymin, xmax, ymax) in the local frame.

    Diagonal lattice: for each of two perpendicular horizontal directions, two
    families of walls leaning +45° and -45° from the print axis. Within a layer
    each family is a set of parallel lines `grid_spacing` apart that shift
    sideways by one layer height per layer. With settings.lattice_dir set,
    only the two families running along that direction are made, so the
    diamonds appear only in the plane perpendicular to it.

    Radial spokes: rays from `center`; with `turn` (a SpokeTurn) they twist
    about it going up. With settings.spoke_twist == TWIST_BOTH every spoke
    position gets two spokes, one turning each way, which cross the other
    way's spokes halfway between positions: a lattice about the axis.
    """
    lines = []
    rot = math.radians(settings.rotation_deg)
    if settings.pattern == PATTERN_GRID and settings.grid_spacing > 0.0:
        sp = settings.grid_spacing
        slope = math.tan(math.radians(LATTICE_TILT_DEG))
        if settings.lattice_dir is not None:
            dirs = [geom.normalize(settings.lattice_dir)]
        else:
            dirs = [(math.cos(rot + f * math.pi * 0.5), math.sin(rot + f * math.pi * 0.5)) for f in (0, 1)]
        for d in dirs:
            n = geom.perp(d)
            offs = [geom.dot(geom.sub(c, center), n) for c in _corners(bbox)]
            for sign in (1.0, -1.0):
                shear = geom.mul(n, sign * slope)
                # Offsets at z = 0 that reach the bbox anywhere in 0..height.
                lo = min(offs) - (sign * slope * height if sign > 0 else 0.0)
                hi = max(offs) - (sign * slope * height if sign < 0 else 0.0)
                for j in range(int(math.ceil(lo / sp)), int(math.floor(hi / sp)) + 1):
                    o = geom.add(center, geom.mul(n, j * sp))
                    lines.append(PatternLine(len(lines), o, d, False, shear))
    elif settings.pattern == PATTERN_SPOKES and settings.spoke_spacing_deg > 0.0:
        count = max(1, int(math.floor(360.0 / settings.spoke_spacing_deg + 1e-9)))
        for j in range(count):
            ang = rot + math.radians(j * settings.spoke_spacing_deg)
            d = (math.cos(ang), math.sin(ang))
            lines.append(PatternLine(len(lines), center, d, True, turn=turn))
            if turn is not None and settings.spoke_twist == TWIST_BOTH:
                lines.append(PatternLine(len(lines), center, d, True, turn=turn.reversed()))
    return lines


def line_extent(line, bbox, height=0.0):
    """Parameter range along the line that covers the bbox at every height."""
    reach = geom.length(line.shear) * height
    D = max(geom.dist(line.origin, c) for c in _corners(bbox)) + reach + 1.0
    return (0.0 if line.ray else -D), D


def chords(sec, cutset, line, extent, z=0.0):
    """Material intervals along a line: [(t0, elem0, t1, elem1)], sorted.

    elem is the boundary element hit at that end: ('L', loop, edge),
    ('C', cut, edge) or OPEN for the ray origin / extent limits.
    """
    tA, tB = extent
    A, B = line.at(tA, z), line.at(tB, z)
    hits = []
    for index in (sec.index, cutset.index):
        for sid in index.query_seg(A, B, 0.0):
            p, q, tag = index.segs[sid]
            h = geom.seg_intersection(A, B, p, q)
            if h is not None:
                hits.append((tA + h[0] * (tB - tA), tag))
    hits.sort(key=lambda x: x[0])
    ts = [tA] + [h[0] for h in hits] + [tB]
    tags = [OPEN] + [h[1] for h in hits] + [OPEN]
    out = []
    for i in range(len(ts) - 1):
        t0, t1 = ts[i], ts[i + 1]
        if t1 - t0 < TOL:
            continue
        mid = line.at((t0 + t1) * 0.5, z)
        if sec.in_material(mid) and not cutset.contains(mid):
            if out and abs(out[-1][2] - t0) < TOL:
                # tangent touch: merge with the previous material interval
                out[-1] = (out[-1][0], out[-1][1], t1, tags[i + 1])
            else:
                out.append((t0, tags[i], t1, tags[i + 1]))
    return out


def allowed_from_above(chords_above, extent, r):
    """Where a slot may exist so the layer above does not leave a flat roof.

    The void of the layer above (including its cuts), dilated by r. r may be
    a function of the position t along the line (see allowed_for_slot).
    """
    reach = r if callable(r) else (lambda t: r)
    tA, tB = extent
    gaps = []
    cur = tA
    for t0, _, t1, _ in chords_above:
        if t0 > cur:
            gaps.append((cur, t0))
        cur = max(cur, t1)
    if cur < tB:
        gaps.append((cur, tB))
    out = []
    for g0, g1 in gaps:
        g0, g1 = g0 - reach(g0), g1 + reach(g1)
        if out and g0 <= out[-1][1]:
            out[-1] = (out[-1][0], max(out[-1][1], g1))
        else:
            out.append((g0, g1))
    return out


def _intersect_spans(a, b):
    out = []
    i = j = 0
    while i < len(a) and j < len(b):
        lo, hi = max(a[i][0], b[j][0]), min(a[i][1], b[j][1])
        if hi > lo:
            out.append((lo, hi))
        if a[i][1] < b[j][1]:
            i += 1
        else:
            j += 1
    return out


def allowed_for_slot(sec_above, cutset_above, line, extent, z_above, r, width, z=None):
    """allowed_from_above evaluated on the slot's centreline and both edges.

    A slot is `width` wide; the void above must cover its edges as well as
    its centreline, otherwise a corner beside a crossing cut is left as a
    flat roof.

    A twisted spoke also moves sideways between the layers, by t * (turn
    between z and z_above) at distance t from the axis. That uses part of the
    overhang step, so a slot end may only retreat along the spoke by what is
    left: sqrt(r^2 - (t * turn)^2), nothing at the part's outermost radius.
    """
    reach = r
    if line.turn is not None and z is not None:
        dturn = abs(line.turn.at(z_above) - line.turn.at(z))
        reach = lambda t: math.sqrt(max(0.0, r * r - (abs(t) * dturn) ** 2))
    spans = None
    for off in (0.0, -0.475 * width, 0.475 * width):
        shifted = line.offset(off, z_above)
        s = allowed_from_above(chords(sec_above, cutset_above, shifted, extent, z_above), extent, reach)
        spans = s if spans is None else _intersect_spans(spans, s)
    return spans


class StructPlanner:
    def __init__(self, settings, ids):
        self.s = settings
        self.w = settings.struct_width
        self.lw = settings.line_width
        self.s0 = settings.line_width + TOL
        self.min_len = 2.0 * settings.line_width
        self.ids = ids
        self.omitted = []   # (layer, line id, reason)
        # Pattern cuts no wider than one line width may end with a flat top.
        self.thin = settings.struct_width <= settings.line_width + TOL
        self.issues = {}    # layer -> warning issues (reported, not fatal)
        self.roofs = {}     # layer -> flat cut roofs [(length mm, (x, y))] (see planner.note_roof)

    def _elem_dir(self, sec, cutset, e):
        if e[0] == 'L':
            return sec.edge_dir(e[1], e[2])
        return cutset.edge_dir(e[1], e[2])

    def _internal(self, sec, e):
        return e[0] == 'C' or (e[0] == 'L' and not sec.loops[e[1]].is_outer)

    def plan(self, stack, planned, get_section, connect_plans, lines, bbox, progress=None):
        """Top-down over planned layers; returns {layer: [struct cuts]}."""
        out = {li: [] for li in planned}
        if not lines:
            return out
        extents = {ln.id: line_extent(ln, bbox, stack.top_z) for ln in lines}
        above = None  # (layer, section, final cutset, {line: [(lo, hi, side, id)]})
        total = max(1, len(planned))
        for n, li in enumerate(reversed(planned)):
            if progress is not None:
                progress(n / total)
            sec = get_section(li)
            if sec.is_empty:
                above = None
                continue
            cutset = CutSet(sec.index.cell)
            fps = []                 # footprints of all cuts in this layer (for the wall-path check)
            for c in connect_plans[li].cuts:
                cutset.add(c)
                fps.append(vasepath.footprint(c))
            self._base = vasepath.material_counts(sec, fps)   # material loops before pattern cuts
            # slicer wall path before pattern cuts: a dead-end cut must leave it
            # unchanged (where the part itself already has a neck, it differs
            # from the material)
            # (kept up to date as cuts are accepted, so each candidate is a quick trial)
            self._wall = vasepath.WallState(sec, fps, self.lw) if vasepath.available() else None
            self._wall_base = self._wall.counts[1] if self._wall is not None else None
            r = None
            if above is not None:
                r = self.s.overhang_step(stack.dz(above[0]))
            z = stack.mids[li]
            slots_here = {}
            self._used_ids = set()   # a slot id is used once per layer
            line_cuts = {}           # line id -> its slots in this layer
            done_by_dir = {}         # direction key -> lines already planned in this layer
            done_twisted = []        # twisted spokes already planned in this layer
            for ln in lines:
                if ln.misses(sec.bbox, z):
                    continue
                ext = extents[ln.id]
                allowed = None
                prev_slots = []
                if above is not None:
                    za = stack.mids[above[0]]
                    # A cut no wider than a line width may end with a flat top
                    # (the gap bridges itself), so only wider cuts are limited
                    # by the layer above.
                    if not self.thin:
                        allowed = allowed_for_slot(above[1], above[2], ln, ext, za, r, self.w, z)
                    prev_slots = above[3].get(ln.id, [])
                if ln.turn is not None:
                    partners = self._spoke_partners(ln, done_twisted, z)
                else:
                    partners = self._crossing_partners(ln, done_by_dir.get(_dir_key(ln), []), z)
                ignore = {('C', c.id) for pl, _ in partners for c in line_cuts.get(pl.id, [])}
                # At a crossing the partner wall's cut must not hide this wall:
                # both are cut and simply overlap.
                view = cutset
                if ignore:
                    view = CutSet(sec.index.cell)
                    for c in cutset.cuts:
                        if ('C', c.id) not in ignore:
                            view.add(c)
                partner_cuts = [c for pl, _ in partners for c in line_cuts.get(pl.id, [])]
                # Surface movement along this line from one layer to the next
                # (the layer above; for the top layer, the one below, inverted).
                ref = None
                if ln.shear != (0.0, 0.0):
                    if above is not None:
                        ref = (above[1], stack.mids[above[0]], 1.0)
                    elif n + 1 < len(planned):
                        below = list(reversed(planned))[n + 1]
                        ref = (get_section(below), stack.mids[below], -1.0)
                bare_ref = None
                if ref is not None and not ref[0].is_empty:
                    bare_ref = chords(ref[0], CutSet(ref[0].index.cell), ln, ext, ref[1])
                for ch in chords(sec, view, ln, ext, z):
                    recede = self._receding(ch, bare_ref)
                    if recede is not None and ref[2] < 0:
                        recede = tuple(None if v is None else -v for v in recede)
                    attempts = [(ch, recede)]
                    while attempts:
                        piece, rec = attempts.pop(0)
                        cut, meta, reason = self._slot(sec, cutset, ln, piece, allowed, prev_slots, z,
                                                       partner_cuts, rec)
                        problem = self._path_problem(sec, fps, cut) if cut is not None else None
                        if problem is not None:
                            # The slicer's wall path would split (a neck thinner
                            # than a line width, usually at the tip) or drop a
                            # strip of skin: shorten the cut until it does not;
                            # leave it out if nothing is left.
                            cut, meta = self._shorten_for_path(sec, fps, cut, meta)
                            if cut is None:
                                reason = problem
                        if cut is None:
                            if reason is not None:
                                self.omitted.append((li, ln.id, reason))
                            if piece is ch:
                                attempts.extend(self._other_end(ch))
                            continue
                        cutset.add(cut)
                        fps.append(vasepath.footprint(cut))
                        if self._wall is not None:
                            self._wall.add([fps[-1]])
                        out[li].append(cut)
                        line_cuts.setdefault(ln.id, []).append(cut)
                        slots_here.setdefault(ln.id, []).append(meta)
                        # A slot stopped early (e.g. by a surface it only grazes)
                        # leaves the rest of the stretch uncut: cut that from
                        # the other end, so the gap stays short and does not
                        # widen downward layer after layer.
                        rest = self._remainder(piece, meta)
                        if rest is not None:
                            attempts.append((rest, None))
                for pl, converging in ([] if ln.turn is not None else partners):
                    # (Twisted spokes need no filler: the wedge between two
                    # spokes stays joined to the material beyond their tips.)
                    # Converging walls: remove the strip between them. Walls
                    # that touch or overlap: fill too, or the sliver between
                    # their two start points is sealed off against the boundary.
                    if converging or self._touching(ln, pl, z):
                        for f in self._fillers(ln, pl, line_cuts.get(ln.id, []), line_cuts.get(pl.id, []), z,
                                               starts_only=not converging):
                            # The filler keeps the contour whole; if its patch
                            # is not covered by the layer above, report it.
                            if not self._path_ok(sec, fps, f):
                                continue
                            if above is not None and f.width > self.lw + TOL                                     and not roof_ok(f.a, f.b, f.width, above[1], above[2], r):
                                note_roof(self.issues.setdefault(li, set()), self.roofs.setdefault(li, []),
                                          *roof_unsupported(f.a, f.b, f.width, above[1], above[2], r),
                                          f.width, self.lw)
                            cutset.add(f)
                            fps.append(vasepath.footprint(f))
                            if self._wall is not None:
                                self._wall.add([fps[-1]])
                            out[li].append(f)
                done_by_dir.setdefault(_dir_key(ln), []).append(ln)
                if ln.turn is not None:
                    done_twisted.append(ln)
            above = (li, sec, cutset, slots_here)
        return out

    # ----- lattice wall crossings -----------------------------------------------

    def _crossing_partners(self, ln, same_dir, z):
        """Lines of the opposite lean that are within one cut width plus one
        line width of ln in this layer (a +45°/-45° wall crossing).

        Returns [(line, converging)] where converging means the two walls
        approach each other going up (below the crossing).
        """
        if ln.shear == (0.0, 0.0):
            return []
        n = geom.perp(ln.dir)
        out = []
        for pl in same_dir:
            if geom.dot(pl.shear, ln.shear) >= 0.0:
                continue
            gap = geom.dot(geom.sub(ln.origin_at(z), pl.origin_at(z)), n)
            if abs(gap) >= self.w + self.lw:
                continue
            rate = geom.dot(geom.sub(ln.shear, pl.shear), n)   # d(gap)/dz
            out.append((pl, gap * rate < 0.0))
        return out

    @staticmethod
    def _spoke_partners(ln, done, z):
        """Spokes twisting the other way that point roughly the same way as ln
        at height z (a spoke lattice crossing).

        Two rays from the same axis only come close near the axis, so treating
        them as partners only relaxes the clearance check there, and _slot only
        lets them overlap when both start from the same element at the same end
        (e.g. the hole around the axis). Returns [(line, converging)] where
        converging means their angle apart shrinks going up.
        """
        out = []
        d = ln.dir_at(z)
        for pl in done:
            if pl.turn is None or pl.turn.sign == ln.turn.sign:
                continue
            e = pl.dir_at(z)
            if geom.dot(d, e) <= 0.0:
                continue
            gap = math.atan2(geom.cross(e, d), geom.dot(e, d))       # angle from pl to ln
            rate = ln.turn.sign - pl.turn.sign                          # sign of d(gap)/dz
            out.append((pl, gap * rate < 0.0))
        return out

    def _touching(self, ln, pl, z):
        n = geom.perp(ln.dir)
        gap = abs(geom.dot(geom.sub(ln.origin_at(z), pl.origin_at(z)), n))
        return gap <= self.w + TOL

    def _fillers(self, ln, pl, cuts_a, cuts_b, z, starts_only=False):
        """Below a crossing, remove the strip between two converging walls.

        The strip narrows by one layer height per layer on each side, so the
        removed region is self-supporting and no sliver thinner than a line is
        left. Above the crossing the walls diverge and the thin wedge between
        them is kept (it is a corner, like the wedge where a cut meets a wall).
        """
        n = geom.perp(ln.dir)
        d = ln.dir
        oa = geom.dot(ln.origin_at(z), n)
        ob = geom.dot(pl.origin_at(z), n)
        gap = abs(oa - ob)
        if gap < TOL:
            return []
        mid = (oa + ob) * 0.5
        out = []
        for ca in cuts_a:
            ta = sorted((geom.dot(ca.a, d), geom.dot(ca.b, d)))
            forward = geom.dot(ca.b, d) > geom.dot(ca.a, d)   # both start at the same end
            for cb in cuts_b:
                if cb.start_elem != ca.start_elem or (geom.dot(cb.b, d) > geom.dot(cb.a, d)) != forward:
                    continue   # only walls sharing their start overlap (see _slot)
                tb = sorted((geom.dot(cb.a, d), geom.dot(cb.b, d)))
                if min(ta[1], tb[1]) - max(ta[0], tb[0]) < TAIL_MIN:
                    continue
                # From the earlier start (so no sliver between the two walls is
                # closed off against the boundary) to the nearer tip (beyond
                # it the strip stays open towards the stop-short land).
                if forward:
                    t0, t1 = min(ta[0], tb[0]), min(ta[1], tb[1])
                    if starts_only:   # only the sliver between the two start points
                        t1 = min(t1, max(ta[0], tb[0]) + TAIL_MIN)
                else:
                    t0, t1 = max(ta[0], tb[0]), max(ta[1], tb[1])
                    if starts_only:
                        t0 = max(t0, min(ta[1], tb[1]) - TAIL_MIN)
                a = geom.add(geom.mul(n, mid), geom.mul(d, t0))
                b = geom.add(geom.mul(n, mid), geom.mul(d, t1))
                out.append(Cut(self.ids(), 'struct', a, b, gap, start_elem=('C', ca.id), line=FILLER_LINE,
                               z=z))
        return out

    def _path_ok(self, sec, fps, cut):
        return self._path_problem(sec, fps, cut) is None

    def _path_problem(self, sec, fps, cut):
        """None when the slicer handles the cut as planned, else the reason:
        its wall path would split, or it would drop a strip of the part's skin
        (the cut runs closer than a line width along a surface, e.g. a lattice
        wall sweeping past a round leading edge)."""
        fp = vasepath.footprint(cut)
        ok, _ = vasepath.keeps_topology(sec, fps, fp, self._base, self.lw, self._wall_base, self._wall)
        if not ok:
            return REASON_WALL_PATH
        if vasepath.loses_skin(sec, fps, [fp], self.lw):
            return REASON_SKIN
        return None

    def _shorten_for_path(self, sec, fps, cut, meta):
        """Longest shortening of `cut` (from its tip) that keeps the slicer's
        wall path intact, as (cut, meta), or (None, None)."""
        d = cut.dir
        L = cut.length

        def at(length):
            c = Cut(cut.id, cut.kind, cut.a, geom.add(cut.a, geom.mul(d, length)), cut.width,
                    start_elem=cut.start_elem, line=cut.line, ext_a=cut.ext_a, ext_b=cut.ext_b,
                    exterior=cut.exterior, shear=cut.shear, z=cut.z)
            c.far = None if length < L - TOL else cut.far    # no longer faces its far element
            return c

        def ok(length):
            return self._path_ok(sec, fps, at(length))

        lo_len = min(self.min_len, L)
        if not ok(lo_len):
            return None, None
        good, bad = lo_len, L
        for _ in range(12):
            m = 0.5 * (good + bad)
            if ok(m):
                good = m
            else:
                bad = m
        # back off from the limit: box fitting and meshing move ends by
        # hundredths of a millimetre, which must not reopen the neck
        good = max(lo_len, good - PATH_MARGIN)
        if not ok(good):
            return None, None
        new = at(good)
        lo, hi, side, cid = meta
        meta = (lo, lo + good, side, cid) if side == 0 else (hi - good, hi, side, cid)
        return new, meta

    def _worth(self, t0, t1):
        return t1 - t0 > self.min_len + self.s.stop_short + self.lw

    def _remainder(self, ch, meta):
        """The uncut part of a chord after a slot, as a chord that can only
        start from its other (boundary) end; None if too short or no boundary."""
        t0, e0, t1, e1 = ch
        lo, hi, side, _ = meta
        if side == 0:
            if e1[0] in ('L', 'C') and self._worth(hi, t1):
                return (hi, OPEN, t1, e1)
        elif e0[0] in ('L', 'C') and self._worth(t0, lo):
            return (t0, e0, lo, OPEN)
        return None

    def _other_end(self, ch):
        """After a failed slot: the same chord forced to start from each end."""
        t0, e0, t1, e1 = ch
        if e0[0] not in ('L', 'C') or e1[0] not in ('L', 'C') or not self._worth(t0, t1):
            return []
        return [((t0, OPEN, t1, e1), None), ((t0, e0, t1, OPEN), None)]

    @staticmethod
    def _cut_span(ln, c, z=0.0):
        """(lo, hi, side) of a cut on the same direction as ln, in ln's t."""
        d = ln.dir_at(z)
        o = geom.dot(ln.origin_at(z), d)     # t is measured from the line origin
        ta, tb = geom.dot(c.a, d) - o, geom.dot(c.b, d) - o
        return min(ta, tb), max(ta, tb), (0 if tb > ta else 1)

    @staticmethod
    def _receding(ch, bare_above):
        """How far each surface end of the chord moves inward going one layer up.

        A tilted wall sweeps along an oblique surface; at one end the surface
        moves inward going up (the chord recedes), at the other it moves out.
        Starting the slot at the receding end puts its tip at the advancing
        end, where it never has to retreat faster than the overhang limit.
        Returns (end0, end1) in mm, None for ends not on a surface, or None.
        """
        if not bare_above:
            return None
        t0, e0, t1, e1 = ch
        best = None
        for a0, _, a1, _ in bare_above:
            ov = min(a1, t1) - max(a0, t0)
            if ov > 0.0 and (best is None or ov > best[0]):
                best = (ov, a0, a1)
        if best is None:
            return None
        _, a0, a1 = best
        return ((a0 - t0) if e0[0] == 'L' else None, (t1 - a1) if e1[0] == 'L' else None)

    def _slot(self, sec, cutset, ln, ch, allowed, prev_slots, z, partner_cuts=(), recede=None):
        t0, e0, t1, e1 = ch
        ends = [(0, e0), (1, e1)]
        options = [side for side, e in ends if e[0] in ('L', 'C')]
        if not options:
            return None, None, None
        internal = [s for s in options if self._internal(sec, ends[s][1])]
        pool = internal or options
        side = pool[0]
        # A new slot starts at the end whose surface recedes going up; an
        # existing slot (from the layer above) keeps its start end.
        if recede is not None and 0 in pool and 1 in pool and None not in recede \
                and abs(recede[0] - recede[1]) > TOL:
            side = 0 if recede[0] > recede[1] else 1
        for lo, hi, pside, _ in prev_slots:
            if min(hi, t1) - max(lo, t0) > 0 and pside in pool:
                side = pside
                break
        # Crossing partners (walls of the opposite lean running alongside):
        # a partner may overlap this wall only if both start from the same
        # element at the same end. Otherwise their overlap would join two
        # different boundaries (a second connection, i.e. a cut-off piece),
        # so any other partner cut stays an ordinary obstacle.
        spans = [(self._cut_span(ln, c, z), c) for c in partner_cuts]
        near = [(sp, c) for sp, c in spans if min(sp[1], t1) - max(sp[0], t0) > 0.0]
        if near:
            def matches(sd):
                key = (ends[sd][1][0], ends[sd][1][1])
                return [c for sp, c in near if sp[2] == sd and c.start_elem == key]
            counts = {sd: len(matches(sd)) for sd in options}
            best = max(options, key=lambda sd: counts[sd])
            if counts[best] > 0:
                side = best
            ignore = frozenset(('C', c.id) for c in matches(side))
        else:
            ignore = frozenset()
        stop = self.s.stop_short
        if side == 0:
            ts, far_e = t0, e1
            tip = t1 - stop if far_e[0] != 'O' else t1
        else:
            ts, far_e = t1, e0
            tip = t0 + stop if far_e[0] != 'O' else t0
        lo, hi = min(ts, tip), max(ts, tip)
        if hi - lo < self.min_len:
            return None, None, REASON_SHORT

        if allowed is not None:
            span = None
            for a0, a1 in allowed:
                if a0 - TOL <= ts <= a1 + TOL:
                    span = (a0, a1)
                    break
            if span is None:
                return None, None, ISSUE_OVERHANG
            clipped = min(hi, span[1]) < hi - TOL or max(lo, span[0]) > lo + TOL
            lo, hi = max(lo, span[0]), min(hi, span[1])
            if hi - lo < TAIL_MIN:
                return None, None, ISSUE_OVERHANG
        else:
            clipped = False
        # A slot shortened by the overhang rule is the 45° tapered end of a
        # slot column; it must be kept however short, or the column could
        # never grow back in the layers below.
        floor = TAIL_MIN if clipped else self.min_len

        start_e = ends[side][1]
        a = ln.at(ts, z)
        d = ln.dir_at(z)
        direction = d if side == 0 else (-d[0], -d[1])
        L = hi - lo
        exempt = junction_exempt(self.lw, self.w, direction, self._elem_dir(sec, cutset, start_e))
        if exempt is None:
            return None, None, ISSUE_NARROW
        own = {(start_e[0], start_e[1]): (exempt * JUNCTION_MARGIN, 1e9)}
        if start_e[0] == 'C':
            # Cuts overlapping the start cut (a crossing partner, a strip
            # filler) form one opening with it; treat them all as the start.
            for oid in touching_cuts(cutset, start_e[1]):
                own[('C', oid)] = own[(start_e[0], start_e[1])]
        need = self.lw - TOL
        stop = self.s.stop_short

        def clear(length):
            # Every wall of the slot keeps a full line width from every surface
            # and cut, including (away from the junction) the surface it starts
            # from: the slicer drops material thinner than a line, which would
            # either act as a second connection or delete the part's skin there
            # (e.g. a lattice wall drifting towards a side face).
            b = geom.add(a, geom.mul(direction, length))
            if not rect_clear(sec, cutset, a, b, self.w, need, own, ignore):
                return False
            # The stop-short land in front of the tip, across the slot's full
            # width, so on a round or angled surface both walls keep it.
            ahead = geom.add(b, geom.mul(direction, stop - TOL))
            shifted = {k: (max(0.0, v[0] - length), 1e9) for k, v in own.items()}
            return rect_clear(sec, cutset, b, ahead, self.w, TOL, shifted, ignore)

        if not clear(L):
            if L <= floor or not clear(floor):
                return None, None, ISSUE_NARROW
            good, bad = floor, L
            for _ in range(10):
                m = (good + bad) * 0.5
                if clear(m):
                    good = m
                else:
                    bad = m
            L = good
        b = geom.add(a, geom.mul(direction, L))
        cid = None
        nlo, nhi = (ts, ts + L) if side == 0 else (ts - L, ts)
        for plo, phi, pside, pid in prev_slots:
            if pside == side and min(phi, nhi) - max(plo, nlo) > 0 and pid not in self._used_ids:
                cid = pid
                break
        if cid is None:
            cid = self.ids()
        self._used_ids.add(cid)
        ext_a = overshoot_into_void(sec, cutset, a, (-direction[0], -direction[1]), self.w, line_width=self.lw)
        if ext_a is None:
            # one wall would stop short of the surface it starts from (too
            # shallow a junction): the slicer would see only one wall open
            return None, None, ISSUE_NARROW
        cut = Cut(cid, 'struct', a, b, self.w, start_elem=(start_e[0], start_e[1]), line=ln.id,
                  ext_a=ext_a, ext_b=0.0,
                  exterior=not self._internal(sec, start_e), shear=ln.shear, z=z)
        far_pt = ln.at(t1 if side == 0 else t0, z)
        # Offer the slot for bridging only while its tip sits at the natural
        # stop-short distance: a bridge is meant to cross that short land.
        if far_e[0] in ('L', 'C') and geom.dist(b, far_pt) <= self.s.stop_short + 0.05:
            cut.far = ((far_e[0], far_e[1]), far_pt)
        return cut, (nlo, nhi, side, cid), None
