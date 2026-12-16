"""Turn per-layer cut plans into 3D boxes (a staircase over the layer bands).

Cuts on tilted lattice walls carry a `shear` (sideways movement per mm of
height); their boxes are slanted blocks that follow the wall between layers.
Both ends of a box may also move with height along straight lines, in which
case its end faces slant along those lines. Consecutive layers merge into one
box only while every planned end lies within END_TOL of those lines, so a box
never removes material the plan did not (the 0.02 mm boundary overshoot
covers the tolerance).
"""
import math

from . import geom

LATERAL_TOL = 0.005   # mm, max sideways deviation to merge layers into one box
ANGLE_TOL = 1e-3      # rad
END_TOL = 0.01        # mm, max deviation of a planned end from its box's end line
Z_OVERLAP = 0.001     # mm, vertical overlap between stacked boxes


class Box:
    __slots__ = ('group', 'kind', 'origin', 'dir', 's0', 's1', 'width', 'z0', 'z1',
                 'first', 'last', 'b_tip', 'shear', 'z_ref', 'z_fit', 'k0', 'k1', 'starts', 'ends')

    def __init__(self, group, kind, origin, direction, s0, s1, width, first, b_tip,
                 shear=(0.0, 0.0), z_ref=0.0, z_fit=0.0):
        self.group = group
        self.kind = kind
        self.origin = origin    # at height z_ref
        self.dir = direction
        self.s0 = s0            # start / end positions along dir at height z_fit
        self.s1 = s1
        self.k0 = 0.0           # their change per mm of height
        self.k1 = 0.0
        self.width = width
        self.first = first
        self.last = first
        self.b_tip = b_tip
        self.shear = shear      # origin moves by shear * (z - z_ref)
        self.z_ref = z_ref
        self.z_fit = z_fit
        self.starts = [(z_fit, s0)]
        self.ends = [(z_fit, s1)]
        self.z0 = self.z1 = 0.0

    @property
    def sheared(self):
        return self.shear[0] != 0.0 or self.shear[1] != 0.0

    @property
    def slanted_ends(self):
        return self.k0 != 0.0 or self.k1 != 0.0

    def origin_at(self, z):
        return (self.origin[0] + self.shear[0] * (z - self.z_ref),
                self.origin[1] + self.shear[1] * (z - self.z_ref))

    def start_at(self, z):
        return self.s0 + self.k0 * (z - self.z_fit)

    def tip_at(self, z):
        return self.s1 + self.k1 * (z - self.z_fit)

    @property
    def s0_min(self):
        return min(self.start_at(self.z0), self.start_at(self.z1))

    @property
    def s1_max(self):
        return max(self.tip_at(self.z0), self.tip_at(self.z1))

    @property
    def length(self):
        """Shortest length over the box's height."""
        return min(self.tip_at(self.z0) - self.start_at(self.z0), self.tip_at(self.z1) - self.start_at(self.z1))

    @property
    def planned_length(self):
        """Shortest length at the layers the box was built from."""
        return min(self.tip_at(z) - self.start_at(z) for z, _ in self.starts)

    def center_at(self, z):
        return geom.add(self.origin_at(z), geom.mul(self.dir, (self.s0_min + self.s1_max) * 0.5))


def _v3_cross(a, b):
    return (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])


def _v3_unit(a):
    n = math.sqrt(a[0] * a[0] + a[1] * a[1] + a[2] * a[2])
    return (a[0] / n, a[1] / n, a[2] / n)


def tool_pieces(bx):
    """Oriented boxes whose intersection is the 3D cut tool of `bx`.

    Each piece is (center, length_dir, width_dir, length, width, height) in mm
    in the local frame; height runs along length_dir x width_dir.
      1. a horizontal slab between z0 and z1 spanning the along-cut range
      2. for tilted lattice walls: the wall slab (in-layer width = cut width)
      3. for end faces that move with height: a half-space box per end
    """
    d3 = (bx.dir[0], bx.dir[1], 0.0)
    p3 = (-bx.dir[1], bx.dir[0], 0.0)
    zc = 0.5 * (bx.z0 + bx.z1)
    H = bx.z1 - bx.z0
    s_lo, s_hi = bx.s0_min, bx.s1_max
    oc = bx.origin_at(zc)
    sm = 0.5 * (s_lo + s_hi)
    center = (oc[0] + bx.dir[0] * sm, oc[1] + bx.dir[1] * sm, zc)
    if not bx.sheared and not bx.slanted_ends:
        return [(center, d3, p3, s_hi - s_lo, bx.width, H)]
    reach = math.hypot(bx.shear[0], bx.shear[1]) * H
    pieces = [(center, d3, p3, s_hi - s_lo, bx.width + (reach + 2.0 if bx.sheared else 0.0), H)]
    if bx.sheared:
        u = (bx.shear[0], bx.shear[1], 1.0)
        n3 = _v3_unit(_v3_cross(d3, u))
        nh = math.hypot(n3[0], n3[1])
        pieces.append((center, d3, n3, s_hi - s_lo + 2.0, bx.width * nh, H / nh + 2.0))
    big = 4.0 * (s_hi - s_lo + H + bx.width) + 10.0
    for k, s_at, outward in ((bx.k0, bx.start_at, -1.0), (bx.k1, bx.tip_at, 1.0)):
        if k == 0.0:
            continue
        s = s_at(zc)
        e = (oc[0] + bx.dir[0] * s, oc[1] + bx.dir[1] * s, zc)
        v = (bx.shear[0] + bx.dir[0] * k, bx.shear[1] + bx.dir[1] * k, 1.0)
        nt = _v3_unit(_v3_cross(p3, v))
        if (nt[0] * d3[0] + nt[1] * d3[1]) * outward < 0.0:
            nt = (-nt[0], -nt[1], -nt[2])
        c = (e[0] - nt[0] * big * 0.5, e[1] - nt[1] * big * 0.5, e[2] - nt[2] * big * 0.5)
        pieces.append((c, nt, p3, big, big, big))
    return pieces


def in_pieces(pieces, p):
    """Point-in-tool test for tool_pieces (used by the offline tests)."""
    for c, l, w, L, W, Hh in pieces:
        h = _v3_cross(l, w)
        r = (p[0] - c[0], p[1] - c[1], p[2] - c[2])
        for axis, size in ((l, L), (w, W), (h, Hh)):
            if abs(r[0] * axis[0] + r[1] * axis[1] + r[2] * axis[2]) > size * 0.5 + 1e-9:
                return False
    return True


def plan_for_layer(planned, plans_by_layer):
    """Map every layer index to the planned layer whose plan it reuses."""
    mapping = {}
    if not planned:
        return mapping
    for k, li in enumerate(planned):
        nxt = planned[k + 1] if k + 1 < len(planned) else li + 1
        for j in range(li, nxt):
            mapping[j] = li
    return mapping


def _fit(points, outward):
    """Line through the first and last (z, s) point if every planned point
    lies within END_TOL of it, and only on the safe side: the fitted end may
    reach further into the void (outward = +1 along s, -1 against) but never
    less far, and a dead-end tip (outward = 0 for 'shorter only', see below)
    may come out shorter but never longer, so a box never removes more
    material than the plan checked."""
    (za, sa), (zb, sb) = points[0], points[-1]
    k = (sb - sa) / (zb - za)
    for z, s in points:
        dev = sa + k * (z - za) - s          # fitted minus planned
        if abs(dev) > END_TOL or dev * outward < -1e-9:
            return None
    return sa, k


def _extend(bx, c, zi, sa, sb):
    """Try to add layer cut c (at height zi) to box bx. True when merged."""
    back = geom.mul(c.shear, bx.z_ref - c.z)     # back to the box's reference height
    ca, cb = geom.add(c.a, back), geom.add(c.b, back)
    rel = geom.sub(ca, bx.origin)
    if abs(geom.cross(bx.dir, rel)) >= LATERAL_TOL or abs(geom.cross(bx.dir, geom.sub(cb, bx.origin))) >= LATERAL_TOL:
        return False
    off = geom.dot(rel, bx.dir)
    starts = bx.starts + [(zi, off + sa)]
    ends = bx.ends + [(zi, off + sb)]
    # start ends open into void behind them (-s); boundary far ends open
    # forward (+s); dead-end tips must not grow (fitted <= planned: -1)
    f0 = _fit(starts, -1)
    f1 = _fit(ends, -1 if bx.b_tip else 1)
    if f0 is None or f1 is None:
        return False
    if any(e - s <= 0.0 for (_, s), (_, e) in zip(starts, ends)):
        return False
    bx.starts, bx.ends = starts, ends
    bx.s0, bx.k0 = f0
    bx.s1, bx.k1 = f1
    bx.z_fit = starts[0][0]
    return True


def build_boxes(stack, planned, cuts_by_layer, overhang_step):
    """Merge consecutive layers of each cut into boxes. cuts_by_layer: {planned layer: [Cut]}."""
    mapping = plan_for_layer(planned, cuts_by_layer)
    open_boxes = {}
    done = []
    n = len(stack)
    for i in range(stack.first_spiral, n):
        src = mapping.get(i)
        cuts = cuts_by_layer.get(src, []) if src is not None else []
        zi = stack.mids[i]
        seen = set()
        for c in cuts:
            if c.length <= 0.0:
                continue
            key = (c.id, c.kind)
            seen.add(key)
            d = c.dir
            sa = -c.ext_a
            sb = c.length + (0.0 if c.b_is_tip else c.ext_b)
            bx = open_boxes.get(key)
            if bx is not None and bx.last == i - 1 and abs(bx.width - c.width) < 1e-9 \
                    and bx.b_tip == c.b_is_tip and bx.shear == c.shear \
                    and geom.angle_between_dirs(bx.dir, d) < ANGLE_TOL and geom.dot(bx.dir, d) > 0 \
                    and _extend(bx, c, zi, sa, sb):
                bx.last = i
                continue
            if bx is not None:
                done.append(bx)
            open_boxes[key] = Box(c.id, c.kind, c.a, d, sa, sb, c.width, i, c.b_is_tip, c.shear, c.z, zi)
        for key in [k for k in open_boxes if k not in seen]:
            done.append(open_boxes.pop(key))
    done.extend(open_boxes.values())

    for bx in done:
        bx.z0 = (stack.cut_bottom() if bx.first == stack.first_spiral else stack.bands[bx.first][0]) - Z_OVERLAP
        bx.z1 = (stack.top_z + 1.0 if bx.last == n - 1 else stack.bands[bx.last][1]) + Z_OVERLAP
        if bx.first == bx.last:
            # One layer: nothing to slant, keep the box straight.
            bx.k0 = bx.k1 = 0.0
    # Judge boxes by their planned layers; extrapolating the end lines beyond
    # them (e.g. up to part top + 1 mm) says nothing about the cut.
    return [bx for bx in done if bx.planned_length > 0.0]


# ----- batches for subtraction ---------------------------------------------------

def box_extent(bx):
    """(xmin, ymin, zmin, xmax, ymax, zmax) in mm of the 3D tool of a box.

    Its footprint is a rectangle whose corners move linearly with height
    (wall shear, moving ends), so the corners at z0 and z1 bound it."""
    side = geom.perp(bx.dir)
    hw = bx.width * 0.5
    xs, ys = [], []
    for z in (bx.z0, bx.z1):
        o = bx.origin_at(z)
        for s in (bx.start_at(z), bx.tip_at(z)):
            c = geom.add(o, geom.mul(bx.dir, s))
            for off in (-hw, hw):
                p = geom.add(c, geom.mul(side, off))
                xs.append(p[0])
                ys.append(p[1])
    return min(xs), min(ys), bx.z0, max(xs), max(ys), bx.z1


def _apart(a, b, margin):
    return any(a[i + 3] + margin < b[i] or b[i + 3] + margin < a[i] for i in range(3))


def batch_groups(groups, max_size=30, margin=0.05):
    """Split cut groups ({key: [Box]}) into batches whose tools are at least
    `margin` mm apart, so the tools of a batch can be joined and subtracted
    from the body in one boolean: joining tools that do not touch only
    collects separate pieces, while touching or overlapping tools (lattice
    crossings, a slit ending on a pattern cut) would give the modelling
    kernel nearly coincident faces. First fit in the groups' order.
    Returns [[key, ...], ...]."""
    def hull(ext):
        return tuple(min(e[i] for e in ext) for i in range(3)) + tuple(max(e[i] for e in ext) for i in range(3, 6))

    def apart(a, b):
        # whole groups first; box by box only where their hulls overlap
        return _apart(a[0], b[0], margin) or all(_apart(x, y, margin) for x in a[1] for y in b[1])

    batches = []      # [[(hull, box extents) per group], keys]
    for key, bxs in groups.items():
        ext = [box_extent(bx) for bx in bxs]
        g = (hull(ext), ext)
        for members, keys in batches:
            if len(keys) < max_size and all(apart(g, m) for m in members):
                members.append(g)
                keys.append(key)
                break
        else:
            batches.append(([g], [key]))
    return [keys for _, keys in batches]
