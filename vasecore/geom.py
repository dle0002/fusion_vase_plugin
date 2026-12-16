"""Pure-Python 2D geometry primitives and a uniform-grid segment index.

All lengths are millimetres in the local print frame (Z = print direction).
Points are (x, y) tuples.
"""
import math


def sub(a, b):
    return (a[0] - b[0], a[1] - b[1])


def add(a, b):
    return (a[0] + b[0], a[1] + b[1])


def mul(a, s):
    return (a[0] * s, a[1] * s)


def dot(a, b):
    return a[0] * b[0] + a[1] * b[1]


def cross(a, b):
    return a[0] * b[1] - a[1] * b[0]


def length(a):
    return math.hypot(a[0], a[1])


def dist(a, b):
    return math.hypot(a[0] - b[0], a[1] - b[1])


def normalize(a):
    n = length(a)
    if n == 0.0:
        return (0.0, 0.0)
    return (a[0] / n, a[1] / n)


def perp(a):
    return (-a[1], a[0])


def lerp(a, b, t):
    return (a[0] + (b[0] - a[0]) * t, a[1] + (b[1] - a[1]) * t)


def signed_area(pts):
    s = 0.0
    n = len(pts)
    for i in range(n):
        x1, y1 = pts[i]
        x2, y2 = pts[(i + 1) % n]
        s += x1 * y2 - x2 * y1
    return 0.5 * s


def perimeter(pts):
    n = len(pts)
    return sum(dist(pts[i], pts[(i + 1) % n]) for i in range(n))


def bbox_of(pts):
    xs = [p[0] for p in pts]
    ys = [p[1] for p in pts]
    return (min(xs), min(ys), max(xs), max(ys))


def bbox_dist(b1, b2):
    dx = max(0.0, b1[0] - b2[2], b2[0] - b1[2])
    dy = max(0.0, b1[1] - b2[3], b2[1] - b1[3])
    return math.hypot(dx, dy)


def centroid(pts):
    a = signed_area(pts)
    if abs(a) < 1e-12:
        n = len(pts)
        return (sum(p[0] for p in pts) / n, sum(p[1] for p in pts) / n)
    cx = cy = 0.0
    n = len(pts)
    for i in range(n):
        x1, y1 = pts[i]
        x2, y2 = pts[(i + 1) % n]
        c = x1 * y2 - x2 * y1
        cx += (x1 + x2) * c
        cy += (y1 + y2) * c
    return (cx / (6.0 * a), cy / (6.0 * a))


def closest_on_seg(p, a, b):
    """Return (point, t, squared distance) of the closest point to p on segment ab."""
    abx, aby = b[0] - a[0], b[1] - a[1]
    l2 = abx * abx + aby * aby
    if l2 == 0.0:
        t = 0.0
    else:
        t = ((p[0] - a[0]) * abx + (p[1] - a[1]) * aby) / l2
        t = 0.0 if t < 0.0 else (1.0 if t > 1.0 else t)
    q = (a[0] + abx * t, a[1] + aby * t)
    dx, dy = p[0] - q[0], p[1] - q[1]
    return q, t, dx * dx + dy * dy


def point_seg_dist(p, a, b):
    return math.sqrt(closest_on_seg(p, a, b)[2])


def seg_intersection(a, b, c, d):
    """Parameters (t, u) where ab(t) == cd(u), or None if the segments do not cross.

    Collinear overlaps return None; callers treat them through distance checks.
    """
    r = (b[0] - a[0], b[1] - a[1])
    s = (d[0] - c[0], d[1] - c[1])
    den = cross(r, s)
    if den == 0.0:
        return None
    qp = (c[0] - a[0], c[1] - a[1])
    t = cross(qp, s) / den
    u = cross(qp, r) / den
    if -1e-12 <= t <= 1.0 + 1e-12 and -1e-12 <= u <= 1.0 + 1e-12:
        return t, u
    return None


def seg_seg_dist(a, b, c, d):
    if seg_intersection(a, b, c, d) is not None:
        return 0.0
    return min(point_seg_dist(a, c, d), point_seg_dist(b, c, d),
               point_seg_dist(c, a, b), point_seg_dist(d, a, b))


def point_in_polygon(p, pts):
    """Even-odd test."""
    x, y = p
    inside = False
    n = len(pts)
    j = n - 1
    for i in range(n):
        xi, yi = pts[i]
        xj, yj = pts[j]
        if (yi > y) != (yj > y):
            xint = xj + (y - yj) * (xi - xj) / (yi - yj)
            if xint > x:
                inside = not inside
        j = i
    return inside


def rect_corners(a, b, w):
    """Corners of the rectangle of width w centred on segment ab (no end caps)."""
    d = normalize(sub(b, a))
    n = mul(perp(d), w * 0.5)
    return [add(a, n), add(b, n), sub(b, n), sub(a, n)]


def rect_edges(corners):
    return [(corners[i], corners[(i + 1) % 4]) for i in range(4)]


def angle_between_dirs(d1, d2):
    """Unsigned angle between two lines (0..pi/2)."""
    c = abs(dot(normalize(d1), normalize(d2)))
    return math.acos(max(-1.0, min(1.0, c)))


class SegIndex:
    """Uniform grid of tagged segments for neighbourhood and ray queries."""

    def __init__(self, cell):
        self.cell = max(cell, 1e-3)
        self.grid = {}
        self.segs = []  # (a, b, tag)
        self.imax = -(10 ** 9)
        self.ext = (10 ** 9, 10 ** 9, -(10 ** 9), -(10 ** 9))  # cell index extents

    def _cells(self, xmin, ymin, xmax, ymax):
        c = self.cell
        i0, i1 = int(math.floor(xmin / c)), int(math.floor(xmax / c))
        j0, j1 = int(math.floor(ymin / c)), int(math.floor(ymax / c))
        for i in range(i0, i1 + 1):
            for j in range(j0, j1 + 1):
                yield (i, j)

    def add(self, a, b, tag):
        sid = len(self.segs)
        self.segs.append((a, b, tag))
        xmin, xmax = min(a[0], b[0]), max(a[0], b[0])
        ymin, ymax = min(a[1], b[1]), max(a[1], b[1])
        for key in self._cells(xmin, ymin, xmax, ymax):
            self.grid.setdefault(key, []).append(sid)
            if key[0] > self.imax:
                self.imax = key[0]
            self.ext = (min(self.ext[0], key[0]), min(self.ext[1], key[1]),
                        max(self.ext[2], key[0]), max(self.ext[3], key[1]))
        return sid

    def query_box(self, xmin, ymin, xmax, ymax):
        found = set()
        grid = self.grid
        for key in self._cells(xmin, ymin, xmax, ymax):
            ids = grid.get(key)
            if ids:
                found.update(ids)
        return found

    def query_seg(self, a, b, pad):
        return self.query_box(min(a[0], b[0]) - pad, min(a[1], b[1]) - pad,
                              max(a[0], b[0]) + pad, max(a[1], b[1]) + pad)

    def nearest(self, p, accept=None, max_radius=1e9):
        """Closest point on any accepted segment: (dist, point, sid) or None."""
        c = self.cell
        ci, cj = int(math.floor(p[0] / c)), int(math.floor(p[1] / c))
        best = None
        ring = 0
        if not self.grid:
            return None
        e = self.ext
        span = max(abs(ci - e[0]), abs(ci - e[2]), abs(cj - e[1]), abs(cj - e[3])) + 1
        max_ring = min(int(max_radius / c) + 2, span)
        seen = set()
        while ring <= max_ring:
            for i in range(ci - ring, ci + ring + 1):
                for j in range(cj - ring, cj + ring + 1):
                    if max(abs(i - ci), abs(j - cj)) != ring:
                        continue
                    for sid in self.grid.get((i, j), ()):
                        if sid in seen:
                            continue
                        seen.add(sid)
                        a, b, tag = self.segs[sid]
                        if accept is not None and not accept(tag):
                            continue
                        q, t, d2 = closest_on_seg(p, a, b)
                        if best is None or d2 < best[0]:
                            best = (d2, q, sid)
            # Any segment in a ring further out is at least ring*c away.
            if best is not None and math.sqrt(best[0]) <= ring * c:
                break
            ring += 1
        if best is None:
            return None
        d = math.sqrt(best[0])
        if d > max_radius:
            return None
        return d, best[1], best[2]

    def ray_crossings(self, p, accept=None):
        """Number of accepted segments crossed by the ray from p toward +X."""
        c = self.cell
        j = int(math.floor(p[1] / c))
        i0 = int(math.floor(p[0] / c))
        if not self.grid:
            return 0
        imax = self.imax
        count = 0
        seen = set()
        x, y = p
        for i in range(i0, imax + 1):
            for sid in self.grid.get((i, j), ()):
                if sid in seen:
                    continue
                seen.add(sid)
                a, b, tag = self.segs[sid]
                if accept is not None and not accept(tag):
                    continue
                if (a[1] > y) != (b[1] > y):
                    xint = a[0] + (y - a[1]) * (b[0] - a[0]) / (b[1] - a[1])
                    if xint > x:
                        count += 1
        return count
