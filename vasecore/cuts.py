"""Cut representation and the per-layer validity checks shared by all cut kinds.

A cut is a rectangle of `width` centred on the segment a -> b in one layer.

kinds
  connect  a on loop la, b on loop lb; both ends reach their boundaries
  taper    a anchored on loop la, b is a dead-end tip retreating upward
  struct   a starts on `start_elem` (loop or cut), b is a dead-end tip
  bridge   extends a struct slot from its tip across the stop-short land to
           the element it faced, making that slot a connector (both ends reach
           boundaries)
"""
import math

from . import geom
from .section import TOL

EXT_MARGIN = 0.02   # mm, overshoot past a boundary so the boolean really opens it
EXT_CAP = 1.0       # mm, maximum overshoot for grazing angles


class Cut:
    __slots__ = ('id', 'kind', 'a', 'b', 'width', 'la', 'lb', 'start_elem', 'line',
                 'ext_a', 'ext_b', 'exterior', 'shear', 'z', 'far')

    def __init__(self, cid, kind, a, b, width, la=None, lb=None, start_elem=None, line=None,
                 ext_a=0.0, ext_b=0.0, exterior=False, shear=(0.0, 0.0), z=0.0):
        self.id = cid
        self.kind = kind
        self.a = a
        self.b = b
        self.width = width
        self.la = la
        self.lb = lb
        self.start_elem = start_elem
        self.line = line
        self.ext_a = ext_a
        self.ext_b = ext_b
        self.exterior = exterior
        # Tilted walls: sideways movement per mm of height, and the layer z of a/b.
        self.shear = shear
        self.z = z
        # struct slots: (element key, point) the tip stops short of, or None
        self.far = None

    @property
    def length(self):
        return geom.dist(self.a, self.b)

    @property
    def dir(self):
        return geom.normalize(geom.sub(self.b, self.a))

    @property
    def b_is_tip(self):
        return self.kind not in ('connect', 'bridge')

    def corners(self):
        return geom.rect_corners(self.a, self.b, self.width)


class CutSet:
    """All cuts in one layer, with a segment index over their rectangle edges."""

    def __init__(self, cell=1.0):
        self.cuts = []
        self.by_id = {}
        self.index = geom.SegIndex(cell)

    max_width = 0.0

    def add(self, cut):
        self.cuts.append(cut)
        self.by_id[cut.id] = cut
        self.max_width = max(self.max_width, cut.width)
        for i, (p, q) in enumerate(geom.rect_edges(cut.corners())):
            self.index.add(p, q, ('C', cut.id, i))

    def contains(self, p):
        """True when p lies strictly inside some cut rectangle."""
        pad = self.max_width * 0.5 + TOL
        for sid in self.index.query_box(p[0] - pad, p[1] - pad, p[0] + pad, p[1] + pad):
            cid = self.index.segs[sid][2][1]
            c = self.by_id[cid]
            if _in_rect(p, c):
                return True
        return False

    def near_centerline(self, p, radius, own_width):
        pad = radius + self.max_width + TOL
        for sid in self.index.query_box(p[0] - pad, p[1] - pad, p[0] + pad, p[1] + pad):
            c = self.by_id[self.index.segs[sid][2][1]]
            allow = radius + max(0.0, (c.width - own_width) * 0.5)
            if geom.point_seg_dist(p, c.a, c.b) <= allow + TOL:
                return True
        return False

    def edge_dir(self, cut_id, edge_index):
        c = self.by_id[cut_id]
        d = c.dir
        return d if edge_index in (0, 2) else geom.perp(d)


def _in_rect(p, c):
    d = c.dir
    rel = geom.sub(p, c.a)
    s = geom.dot(rel, d)
    if s <= 0.0 or s >= c.length:
        return False
    return abs(geom.cross(d, rel)) < c.width * 0.5


def touching_cuts(cutset, cut_id):
    """Ids of cuts that overlap or touch cut `cut_id` (one connected opening)."""
    c = cutset.by_id[cut_id]
    edges = geom.rect_edges(c.corners())
    pad = c.width * 0.5 + cutset.max_width + TOL
    out = set()
    for sid in cutset.index.query_seg(c.a, c.b, pad):
        oid = cutset.index.segs[sid][2][1]
        if oid == cut_id or oid in out:
            continue
        o = cutset.by_id[oid]
        oe = geom.rect_edges(o.corners())
        if any(geom.seg_seg_dist(p, q, r, s) <= TOL for p, q in edges for r, s in oe) \
                or any(_in_rect(p, c) for p in o.corners()) or any(_in_rect(p, o) for p in c.corners()):
            out.add(oid)
    return out


def elem_key(tag):
    """('L', loop, edge) / ('C', cut, edge) tag -> element key."""
    return (tag[0], tag[1])


def rect_clear(section, cutset, a, b, width, need, own=None, ignore=(), need_loops=None, only=None):
    """True when the rectangle a-b of `width` keeps `need` distance from all
    boundaries and cuts.

    own:        {element_key: (s_from, s_to)} - for these elements only the part
                of the rectangle between arc lengths s_from..s_to (measured
                from a) is checked; this exempts the junction where the cut
                meets them.
    ignore:     element keys skipped entirely.
    need_loops: distance required from section boundaries, when it differs
                from the distance required from other cuts.
    only:       if given, only these element keys are checked.
    """
    if need_loops is None:
        need_loops = need
    own = own or {}
    L = geom.dist(a, b)
    if L <= 0.0:
        return False
    d = geom.normalize(geom.sub(b, a))
    full = geom.rect_edges(geom.rect_corners(a, b, width))
    sub_cache = {}

    def edges_for(key):
        rng = own.get(key)
        if rng is None:
            return full
        s0, s1 = max(0.0, rng[0]), min(L, rng[1])
        if s1 - s0 <= TOL:
            return None
        k = (s0, s1)
        if k not in sub_cache:
            p0 = geom.add(a, geom.mul(d, s0))
            p1 = geom.add(a, geom.mul(d, s1))
            sub_cache[k] = geom.rect_edges(geom.rect_corners(p0, p1, width))
        return sub_cache[k]

    for index, req in ((section.index, need_loops), (cutset.index if cutset is not None else None, need)):
        if index is None:
            continue
        pad = width * 0.5 + req + TOL
        for sid in index.query_seg(a, b, pad):
            p, q, tag = index.segs[sid]
            key = elem_key(tag)
            if key in ignore or (only is not None and key not in only):
                continue
            edges = edges_for(key)
            if edges is None:
                continue
            for e0, e1 in edges:
                if geom.seg_seg_dist(e0, e1, p, q) < req:
                    return False
    return True


def crosses_boundary(section, a, b, exclude_end_tol=None):
    """True when segment a-b crosses a section boundary away from its ends."""
    L = geom.dist(a, b)
    if L <= 0.0:
        return True
    eps = (exclude_end_tol if exclude_end_tol is not None else TOL * 2) / L
    for sid in section.index.query_seg(a, b, 0.0):
        p, q, _ = section.index.segs[sid]
        hit = geom.seg_intersection(a, b, p, q)
        if hit is not None and eps < hit[0] < 1.0 - eps:
            return True
    return False


def _roof_held(p, old_width, section_next, cutset_next, r, extra):
    """True when point p of an old cut's centreline is void in the next
    layer, or within r of a boundary or cut there (no flat roof over it)."""
    if not section_next.in_material(p):
        return True
    if section_next.nearest_boundary(p, max_radius=r + TOL) is not None:
        return True
    if cutset_next is not None and cutset_next.near_centerline(p, r, old_width):
        return True
    for (ea, eb, ew) in extra:
        allow = r + max(0.0, (ew - old_width) * 0.5)
        if geom.point_seg_dist(p, ea, eb) <= allow + TOL:
            return True
    return False


def _roof_samples(old_a, old_b, r):
    L = geom.dist(old_a, old_b)
    n = max(2, int(math.ceil(L / max(r * 0.5, 0.02))))
    return L, n


def roof_ok(old_a, old_b, old_width, section_next, cutset_next, r, extra=()):
    """Overhang test for the transition from one layer to the next.

    Every point of the old cut's centreline must, in the next layer, be void,
    within r of a boundary, or within r of a cut. Otherwise the new
    downward-facing surface would be flatter than the overhang limit.
    `extra` is a list of (a, b, width) cuts not yet in cutset_next.
    """
    _, n = _roof_samples(old_a, old_b, r)
    return all(_roof_held(geom.lerp(old_a, old_b, i / n), old_width, section_next, cutset_next, r, extra)
               for i in range(n + 1))


def roof_unsupported(old_a, old_b, old_width, section_next, cutset_next, r, extra=()):
    """(length mm, point) of the flat roof roof_ok() objects to: the part of
    the old cut's centreline with material directly above it in the next
    layer, and a point in its middle; (0.0, None) when there is none."""
    L, n = _roof_samples(old_a, old_b, r)
    bad = [i for i in range(n + 1)
           if not _roof_held(geom.lerp(old_a, old_b, i / n), old_width, section_next, cutset_next, r, extra)]
    if not bad:
        return 0.0, None
    return len(bad) * L / n, geom.lerp(old_a, old_b, bad[len(bad) // 2] / n)


MIN_JUNCTION_DEG = 15.0


def junction_exempt(line_width, width, cut_dir, boundary_dir):
    """Length from a junction over which the corner wedge is exempt from the
    residual-width check, or None when the cut meets the boundary too
    obliquely.

    Where a cut of `width` leaves a boundary at angle theta, the material
    wedge beside it reaches `line_width` thickness after
    (line_width + width/2 * cos theta) / sin theta. That wedge is a corner,
    not a strip; beyond it the normal check applies.
    """
    theta = geom.angle_between_dirs(cut_dir, boundary_dir)
    if theta < math.radians(MIN_JUNCTION_DEG):
        return None
    return (line_width + width * 0.5 * math.cos(theta)) / math.sin(theta) + TOL


def overshoot_into_void(sec, cutset, p, d, width, cap=None, line_width=0.4):
    """Extension past end point p (along d, pointing into the void) so the
    cut's centreline AND both walls end inside the void: outside the material
    or inside another cut, by EXT_MARGIN.

    At an angled junction with a curved or oblique boundary one wall reaches
    the boundary later than the centreline; if it stopped short, a hair-thin
    sliver would stay between the cut and the boundary and the slicer would see
    only one wall of the cut open. That matters for cuts narrower than a line
    width (a 0.1 mm slit barely survives the slicer's gap closing, and a sliver
    at its mouth closes it); a wider cut stays clearly open, and extending it
    would only cut an unplanned wedge, so it gets the plain margin. Capped at
    one line width; returns None when a wall cannot reach the void within
    that (the junction is too shallow for a clean opening).
    """
    if width > line_width + TOL:
        return EXT_MARGIN
    n = geom.perp(d)
    # at a shallow junction the far wall needs roughly (width/2)/tan(angle);
    # up to a line width is allowed (the wedge removed is tiny for thin cuts)
    cap = line_width if cap is None else cap
    step = 0.0025
    need = 0.0
    for off in (-0.5 * width, 0.0, 0.5 * width):
        q0 = geom.add(p, geom.mul(n, off))
        t = 0.0
        found = None
        while t <= cap:
            q = geom.add(q0, geom.mul(d, t))
            if not sec.in_material(q) or (cutset is not None and cutset.contains(q)):
                found = t
                break
            t += step
        if found is None:
            return None     # a wall never reaches the void: junction too shallow
        need = max(need, found)
    return need + EXT_MARGIN


def overshoot(cut_dir, boundary_dir, width):
    """Extension past a boundary so the boolean really opens it.

    Only a small margin: at an oblique junction the far corner of the cut
    stays inside the material, leaving a corner wedge (exempt from the width
    check). Extending until both corners clear the boundary would cut into
    material beside the junction that the plan never checked.
    """
    return EXT_MARGIN
