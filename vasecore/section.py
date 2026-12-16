"""Planar sections: loop chaining, containment classification and queries."""
import math

from . import geom

TOL = 0.01  # mm, fixed geometry tolerance (spec section 3)


def chain_polylines(polylines, tol=TOL, close_gaps=0.0):
    """Join open polylines end to end into closed loops.

    Returns (loops, open_count) where loops is a list of point lists without a
    repeated closing point, and open_count is the number of chains that could
    not be closed. close_gaps (mm): afterwards, chains left open are joined
    across gaps up to this size, nearest ends first (a slice whose outline
    has a small piece missing); only the leftovers, so nothing that already
    closed can be joined wrongly.
    """
    loops = []
    open_items = []
    for pl in polylines:
        if len(pl) < 2:
            continue
        if geom.dist(pl[0], pl[-1]) <= tol and len(pl) > 2:
            loops.append(list(pl[:-1]))
        else:
            open_items.append(list(pl))

    cell = tol * 2.0

    def key(p):
        return (int(math.floor(p[0] / cell)), int(math.floor(p[1] / cell)))

    ends = {}
    for idx, pl in enumerate(open_items):
        for which, p in ((0, pl[0]), (1, pl[-1])):
            ends.setdefault(key(p), []).append((idx, which))

    used = [False] * len(open_items)

    def find_next(p):
        ki, kj = key(p)
        best = None
        for di in (-1, 0, 1):
            for dj in (-1, 0, 1):
                for idx, which in ends.get((ki + di, kj + dj), ()):
                    if used[idx]:
                        continue
                    q = open_items[idx][0] if which == 0 else open_items[idx][-1]
                    d = geom.dist(p, q)
                    if d <= tol and (best is None or d < best[0]):
                        best = (d, idx, which)
        return best

    open_chains = []
    for start in range(len(open_items)):
        if used[start]:
            continue
        used[start] = True
        chain = list(open_items[start])
        closed = False
        while True:
            if geom.dist(chain[0], chain[-1]) <= tol and len(chain) > 2:
                closed = True
                break
            nxt = find_next(chain[-1])
            if nxt is None:
                break
            _, idx, which = nxt
            used[idx] = True
            seg = open_items[idx] if which == 0 else list(reversed(open_items[idx]))
            chain.extend(seg[1:])
        if closed:
            loops.append(chain[:-1])
        else:
            open_chains.append(chain)
    if close_gaps > 0.0 and open_chains:
        closed, open_chains = _bridge_gaps(open_chains, close_gaps)
        loops.extend(closed)
    return loops, len(open_chains)


def _bridge_gaps(chains, gap):
    """Join open chains end to end across gaps up to `gap`, nearest first,
    closing a chain on itself when that is nearer. (closed loops, chains left open)."""
    chains = [list(c) for c in chains]
    loops, left = [], []
    while chains:
        c = chains.pop(0)
        for _ in range(2):              # extend at the tail, then (reversed) at the head
            while True:
                tail = c[-1]
                best = None
                for i, o in enumerate(chains):
                    for rev in (False, True):
                        d = geom.dist(tail, o[-1] if rev else o[0])
                        if d <= gap and (best is None or d < best[0]):
                            best = (d, i, rev)
                self_d = geom.dist(tail, c[0]) if len(c) > 2 else None
                if self_d is not None and self_d <= gap and (best is None or self_d <= best[0]):
                    break
                if best is None:
                    break
                _, i, rev = best
                o = chains.pop(i)
                c.extend(reversed(o) if rev else o)
            if len(c) > 2 and geom.dist(c[-1], c[0]) <= gap:
                break
            c.reverse()
        if len(c) > 2 and geom.dist(c[-1], c[0]) <= gap:
            loops.append(c)
        else:
            left.append(c)
    return loops, left


def clean_loop(pts, tol=TOL):
    out = []
    for p in pts:
        if not out or geom.dist(out[-1], p) > tol * 0.1:
            out.append((float(p[0]), float(p[1])))
    while len(out) > 1 and geom.dist(out[0], out[-1]) <= tol * 0.1:
        out.pop()
    return out


class Loop:
    __slots__ = ('id', 'pts', 'area', 'bbox', 'perim', 'depth', 'parent', 'island')

    def __init__(self, lid, pts):
        self.id = lid
        self.pts = pts
        self.area = geom.signed_area(pts)
        self.bbox = geom.bbox_of(pts)
        self.perim = geom.perimeter(pts)
        self.depth = 0
        self.parent = None
        self.island = None

    @property
    def is_outer(self):
        """True when this loop bounds material from outside (even depth)."""
        return self.depth % 2 == 0


class Island:
    __slots__ = ('id', 'outer', 'holes')

    def __init__(self, iid, outer):
        self.id = iid
        self.outer = outer
        self.holes = []

    @property
    def loop_ids(self):
        return [self.outer] + list(self.holes)


class Section:
    """One planar cross-section of the body in the local frame."""

    def __init__(self, raw_loops, tol=TOL, open_chains=0):
        self.tol = tol
        self.flags = set()
        if open_chains:
            self.flags.add('open_wire')
        self.loops = []
        for pts in raw_loops:
            pts = clean_loop(pts, tol)
            if len(pts) < 3:
                self.flags.add('degenerate')
                continue
            area = geom.signed_area(pts)
            if abs(area) < tol * tol:
                self.flags.add('degenerate')
                continue
            self.loops.append(Loop(len(self.loops), pts))

        total_edges = sum(len(l.pts) for l in self.loops)
        if self.loops:
            self.bbox = (min(l.bbox[0] for l in self.loops), min(l.bbox[1] for l in self.loops),
                              max(l.bbox[2] for l in self.loops), max(l.bbox[3] for l in self.loops))
            avg = sum(l.perim for l in self.loops) / max(1, total_edges)
            cell = min(5.0, max(0.2, avg * 4.0))
        else:
            self.bbox = (0.0, 0.0, 0.0, 0.0)
            cell = 1.0
        self.index = geom.SegIndex(cell)
        for lp in self.loops:
            n = len(lp.pts)
            for i in range(n):
                self.index.add(lp.pts[i], lp.pts[(i + 1) % n], ('L', lp.id, i))

        self._classify()
        self._check_intersections()

    # ----- construction helpers -------------------------------------------------

    def _classify(self):
        order = sorted(self.loops, key=lambda l: -abs(l.area))
        placed = []
        for lp in order:
            parent = None
            probe = lp.pts[0]
            for cand in reversed(placed):  # smallest first
                b = cand.bbox
                if not (b[0] <= lp.bbox[0] and b[1] <= lp.bbox[1] and b[2] >= lp.bbox[2] and b[3] >= lp.bbox[3]):
                    continue
                cid = cand.id
                n = self.index.ray_crossings(probe, accept=lambda t, cid=cid: t[1] == cid)
                if n % 2 == 1:
                    parent = cand
                    break
            if parent is not None:
                lp.parent = parent.id
                lp.depth = parent.depth + 1
            placed.append(lp)
            # keep 'placed' ordered by decreasing area so reversed() is smallest first
        self.islands = []
        for lp in sorted(self.loops, key=lambda l: l.depth):
            if lp.is_outer:
                isl = Island(len(self.islands), lp.id)
                lp.island = isl.id
                self.islands.append(isl)
            else:
                par = self.loops[lp.parent]
                lp.island = par.island
                self.islands[par.island].holes.append(lp.id)

    def _check_intersections(self):
        tol = self.tol
        segs = self.index.segs
        for sid, (a, b, tag) in enumerate(segs):
            for oid in self.index.query_seg(a, b, tol):
                if oid <= sid:
                    continue
                c, d, otag = segs[oid]
                if otag[1] == tag[1]:
                    n = len(self.loops[tag[1]].pts)
                    di = abs(otag[2] - tag[2])
                    if di <= 1 or di == n - 1:
                        continue
                if geom.seg_seg_dist(a, b, c, d) < tol:
                    self.flags.add('ambiguous')
                    return

    # ----- queries -------------------------------------------------------------

    @property
    def is_empty(self):
        return not self.loops

    def in_material(self, p):
        return self.index.ray_crossings(p) % 2 == 1

    def nearest_boundary(self, p, loop_id=None, max_radius=1e9):
        """(dist, point, loop_id, edge_index) of the nearest boundary point."""
        accept = None if loop_id is None else (lambda t: t[1] == loop_id)
        res = self.index.nearest(p, accept=accept, max_radius=max_radius)
        if res is None:
            return None
        d, q, sid = res
        tag = self.index.segs[sid][2]
        return d, q, tag[1], tag[2]

    def edge_dir(self, loop_id, edge_index):
        pts = self.loops[loop_id].pts
        a = pts[edge_index]
        b = pts[(edge_index + 1) % len(pts)]
        return geom.normalize(geom.sub(b, a))

    def walk(self, loop_id, edge_index, point, distance):
        """Move along loop from point (on edge_index) by signed arc distance."""
        pts = self.loops[loop_id].pts
        n = len(pts)
        i = edge_index
        p = point
        remaining = abs(distance)
        step = 1 if distance >= 0 else -1
        guard = 0
        while remaining > 1e-12 and guard < n + 2:
            guard += 1
            target = pts[(i + 1) % n] if step > 0 else pts[i]
            d = geom.dist(p, target)
            if d >= remaining:
                return geom.lerp(p, target, remaining / d), i
            remaining -= d
            p = target
            i = (i + 1) % n if step > 0 else (i - 1) % n
        return p, i

    def loop_sample(self, loop_id, count):
        """Roughly evenly spaced (point, edge_index) samples along a loop."""
        lp = self.loops[loop_id]
        n = len(lp.pts)
        if n <= count:
            return [(lp.pts[i], i) for i in range(n)]
        step = lp.perim / count
        out = []
        acc = 0.0
        next_at = 0.0
        for i in range(n):
            a = lp.pts[i]
            b = lp.pts[(i + 1) % n]
            seg = geom.dist(a, b)
            while next_at <= acc + seg and len(out) < count:
                t = 0.0 if seg == 0 else (next_at - acc) / seg
                out.append((geom.lerp(a, b, t), i))
                next_at += step
            acc += seg
        return out

    def summary(self):
        holes = sum(len(i.holes) for i in self.islands)
        return {'loops': len(self.loops), 'islands': len(self.islands), 'holes': holes}


def sections_equivalent(s1, s2, tol=TOL, samples=16):
    """True when two sections have the same topology and boundaries within tol."""
    if len(s1.loops) != len(s2.loops) or len(s1.islands) != len(s2.islands):
        return False
    if bool(s1.flags) != bool(s2.flags):
        return False
    if not s1.loops:
        return True
    for lp in s1.loops:
        step = max(1, len(lp.pts) // samples)
        for p in lp.pts[::step]:
            res = s2.index.nearest(p, max_radius=tol * 2)
            if res is None or res[0] > tol:
                return False
    for lp in s2.loops:
        step = max(1, len(lp.pts) // samples)
        for p in lp.pts[::step]:
            res = s1.index.nearest(p, max_radius=tol * 2)
            if res is None or res[0] > tol:
                return False
    return True
