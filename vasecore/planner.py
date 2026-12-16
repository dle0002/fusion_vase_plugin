"""Connecting cuts: each layer on its own, the shortest cuts that join its
holes to the outline (nothing is carried over from the layer below)."""
import heapq
import itertools
import math

from . import geom
from .cuts import (Cut, CutSet, rect_clear, crosses_boundary, overshoot_into_void,
                   junction_exempt, touching_cuts, EXT_MARGIN)
from .section import TOL
from . import vasepath

ISSUE_ISLANDS = 'separate_islands'
ISSUE_NO_ROUTE = 'no_valid_route'
ISSUE_BOOLEAN = 'boolean_failure'
ISSUE_NARROW = 'narrow_residual'
ISSUE_OVERHANG = 'overhang_exceeded'
ISSUE_AMBIGUOUS = 'ambiguous_section'
ISSUE_EMPTY = 'empty_section'
ISSUE_WALL_PATH = 'wall_path_split'
ISSUE_SKIN = 'lost_skin'
ISSUE_SOURCE_WALL = 'source_wall_path'
ISSUE_WALL_PATH_NEAR = 'wall_path_near'

ISSUE_TEXT = {
    ISSUE_ISLANDS: 'separate solid islands (needs a material bridge)',
    ISSUE_NO_ROUTE: 'no valid route for a connecting slit',
    ISSUE_BOOLEAN: 'boolean failure',
    ISSUE_NARROW: 'narrow residual material',
    ISSUE_OVERHANG: 'excessive new-cut overhang',
    ISSUE_AMBIGUOUS: 'ambiguous section (touching or open boundaries)',
    ISSUE_EMPTY: 'empty section',
    ISSUE_WALL_PATH: "slicer's wall path splits (a neck thinner than a line width)",
    ISSUE_SKIN: "slicer drops a strip of the part's skin (a cut closer than a line width along a surface)",
    ISSUE_WALL_PATH_NEAR: "neck slightly thinner than a line width (check the slicer's wall there)",
}

NEIGHBOURS = 4      # nearest other loops tried per hole when routing
SAMPLES = 16        # boundary samples per loop and direction when routing
KEEP = 3            # feasible candidates kept per loop pair
STUB = 4.0          # line widths: pattern pieces up to this long may be left out of a layer where they
                    # keep a hole from being connected (connecting cuts come first)
STUB_NEAR = 3.0     # mm: ... if they are this close to that hole
SAME_NEAR = 2.0     # mm: a cut whose ends are this close to a cut on the layer below (and runs the same
SAME_ANGLE = math.radians(5.0)   # way, within this angle) takes its id, so both layers become one box

ROOF_WARN_LENGTH = 3.0    # mm: a flat cut roof (flatter than the overhang limit) is reported when longer
ROOF_WARN_WIDTH = 2.0     # line widths: ... and its cut is wider than this


def note_roof(issues, roofs, length, point, width, line_width):
    """A cut whose top is flatter than the overhang limit: material on the
    next layer forms a flat ceiling over the slot. Recorded in `roofs` as
    (length, point, reported); a warning only when longer than
    ROOF_WARN_LENGTH and the cut wider than ROOF_WARN_WIDTH line widths.
    Vase mode never prints the inside, so the ceiling itself is not printed:
    only the wall crossing the slot's mouth bridges a gap as wide as the cut,
    which matters only for wide cuts."""
    if point is None:
        return
    reported = length > ROOF_WARN_LENGTH and width > ROOF_WARN_WIDTH * line_width
    roofs.append((length, point, reported))
    if reported:
        issues.add(ISSUE_OVERHANG)


class LayerPlan:
    def __init__(self, index):
        self.index = index
        self.cuts = []
        self.issues = set()
        self.roofs = []          # flat cut roofs: (length mm, (x, y), reported) (see note_roof)
        self.unjoined = []       # outlines [(x, y)] of holes no cut could be planned to on this layer
        self.summary = None


class IdGen:
    def __init__(self, start=1):
        self.n = start

    def __call__(self):
        v = self.n
        self.n += 1
        return v


class UnionFind:
    def __init__(self, n):
        self.p = list(range(n))

    def find(self, x):
        p = self.p
        while p[x] != x:
            p[x] = p[p[x]]
            x = p[x]
        return x

    def union(self, a, b):
        ra, rb = self.find(a), self.find(b)
        if ra != rb:
            self.p[ra] = rb


def _ext(sec, cutset, p, d, width, line_width):
    """overshoot_into_void, falling back to its maximum at too-shallow ends
    (connecting slits avoid those through the junction-angle limit)."""
    e = overshoot_into_void(sec, cutset, p, d, width, line_width=line_width)
    return e if e is not None else line_width + EXT_MARGIN


def nearest_on_loop(sec, p, lid):
    """(dist, point, loop_id, edge_index) of the closest point on one loop."""
    lp = sec.loops[lid]
    pb = (p[0], p[1], p[0], p[1])
    if len(lp.pts) <= 64 or geom.bbox_dist(pb, lp.bbox) > 10 * sec.index.cell:
        best = None
        pts = lp.pts
        n = len(pts)
        for i in range(n):
            q, _, d2 = geom.closest_on_seg(p, pts[i], pts[(i + 1) % n])
            if best is None or d2 < best[0]:
                best = (d2, q, i)
        return math.sqrt(best[0]), best[1], lid, best[2]
    return sec.nearest_boundary(p, loop_id=lid)


class ConnectPlanner:
    def __init__(self, settings, ids):
        self.s = settings
        self.w = settings.connect_width
        self.lw = settings.line_width
        self.s0 = settings.line_width + TOL
        self.ids = ids
        self._wall_cache = None
        self.dropped = {}       # layer -> ids of pattern pieces left out so a hole could be connected

    # ----- validity -------------------------------------------------------------

    def feasible(self, sec, cutset, a, la, ea, b, lb, eb):
        L = geom.dist(a, b)
        if L < TOL:
            return False
        d = geom.normalize(geom.sub(b, a))
        xa = junction_exempt(self.lw, self.w, d, sec.edge_dir(la, ea))
        xb = junction_exempt(self.lw, self.w, d, sec.edge_dir(lb, eb))
        if xa is None or xb is None:
            return False
        mid = geom.lerp(a, b, 0.5)
        if not sec.in_material(mid):
            return False
        if cutset is not None and cutset.contains(mid):
            return False
        if crosses_boundary(sec, a, b):
            return False
        own = {('L', la): (xa, L), ('L', lb): (0.0, L - xb)}
        if not rect_clear(sec, cutset, a, b, self.w, self.lw - TOL, own):
            return False
        # both walls must open into the loops at both ends (not e.g. a slit
        # ending exactly at a hole's corner, one wall running past it)
        if overshoot_into_void(sec, None, a, (-d[0], -d[1]), self.w, line_width=self.lw) is None                 or overshoot_into_void(sec, None, b, d, self.w, line_width=self.lw) is None:
            return False
        return not self._splits_path(sec, cutset, a, b, self.w)

    def _splits_path(self, sec, cutset, a, b, width, tip=False):
        """Would adding this cut split the slicer's wall path, or make the
        slicer drop a strip of the part's skin? (Only checked once other cuts
        are known; candidate pre-screening passes None.)"""
        if cutset is None or not vasepath.available():
            return False
        d = geom.normalize(geom.sub(b, a))
        a2 = geom.sub(a, geom.mul(d, EXT_MARGIN))
        b2 = b if tip else geom.add(b, geom.mul(d, EXT_MARGIN))
        others = [vasepath.footprint(c) for c in cutset.cuts]
        new = geom.rect_corners(a2, b2, width)
        return vasepath.adds_split(sec, others, [new], self.lw, self._wall_state(sec, cutset, others)) \
            or vasepath.loses_skin(sec, others, [new], self.lw)

    def _wall_state(self, sec, cutset, footprints):
        """The layer's vasepath.WallState for the cuts in `cutset`, reused
        while the cut set is unchanged (cuts are only ever added to it)."""
        c = self._wall_cache
        if c is None or c[0] is not sec or c[1] is not cutset or c[2] != len(cutset.cuts):
            c = self._wall_cache = (sec, cutset, len(cutset.cuts), vasepath.WallState(sec, footprints, self.lw))
        return c[3]

    def make_cut(self, cid, sec, a, ea, la, b, eb, lb):
        d = geom.normalize(geom.sub(b, a))
        isl = sec.islands[sec.loops[la].island]
        return Cut(cid, 'connect', a, b, self.w, la=la, lb=lb,
                   ext_a=_ext(sec, None, a, (-d[0], -d[1]), self.w, line_width=self.lw),
                   ext_b=_ext(sec, None, b, d, self.w, line_width=self.lw),
                   exterior=(la == isl.outer or lb == isl.outer))

    # ----- routing --------------------------------------------------------------

    def candidates(self, sec, la, lb):
        """Candidate segments (length, pa, ea, pb, eb) between two loops."""
        raw = []
        for src, dst, flip in ((la, lb, False), (lb, la, True)):
            for p, ei in sec.loop_sample(src, SAMPLES):
                q = nearest_on_loop(sec, p, dst)
                pr = (0.0, p, src, ei)
                raw.append((pr, q) if not flip else (q, pr))
                for _ in range(3):
                    pr2 = nearest_on_loop(sec, q[1], src)
                    q2 = nearest_on_loop(sec, pr2[1], dst)
                    moved = geom.dist(pr2[1], pr[1]) + geom.dist(q2[1], q[1])
                    pr, q = pr2, q2
                    if moved < TOL:
                        break
                raw.append((pr, q) if not flip else (q, pr))
        out = []
        for pa, pb in raw:
            out.append((geom.dist(pa[1], pb[1]), pa[1], pa[3], pb[1], pb[3]))
        out.sort(key=lambda c: c[0])
        kept = []
        for c in out:
            if any(geom.dist(c[1], k[1]) < self.lw and geom.dist(c[3], k[3]) < self.lw for k in kept):
                continue
            if self.feasible(sec, None, c[1], la, c[2], c[3], lb, c[4]):
                kept.append(c)
                if len(kept) >= KEEP:
                    break
        return kept

    def connect(self, sec, island, cutset, uf, roots, prev=()):
        """Join all loops of the island into one outline with the shortest cuts.

        Kruskal over the loops' components, shortest candidate first, with
        no preference between targets: a cut from a hole may end on another
        hole, on the outer loop, or on the side of a cut already there (a
        pattern cut, a bridge, or a cut added here before), which joins the
        hole to the loop that cut belongs to. roots: {cut id: loop it is
        attached to} for the pattern cuts and bridges. prev: the connecting
        cuts of the layer below; a cut in the same place as one of them counts
        settings.prefer_below shorter. Returns the new cuts."""
        loops = island.loop_ids
        if len({uf.find(l) for l in loops}) <= 1:
            return []
        by_id = {c.id: c for c in cutset.cuts}
        targets = {cid: root for cid, root in roots.items()
                   if root is not None and cid in by_id and sec.loops[root].island == island.id}
        heap, tie = [], itertools.count()
        bonus = max(0.0, self.s.prefer_below)

        def push_to_cuts(cids):
            for h in island.holes:
                hb = sec.loops[h].bbox
                near = [cid for cid in cids if uf.find(targets[cid]) != uf.find(h)]
                near.sort(key=lambda cid: geom.bbox_dist(hb, geom.bbox_of(by_id[cid].corners())))
                for cid in near[:2 * NEIGHBOURS]:
                    cand = self._to_cut(sec, h, by_id[cid])
                    if cand is not None:
                        heapq.heappush(heap, (cand[0], next(tie), 'C', h, cid, cand))

        pairs = set()
        for h in island.holes:
            others = [l for l in loops if l != h and uf.find(l) != uf.find(h)]
            others.sort(key=lambda l: geom.bbox_dist(sec.loops[h].bbox, sec.loops[l].bbox))
            near = others[:NEIGHBOURS]
            if island.outer in others and island.outer not in near:
                near.append(island.outer)
            for l in near:
                pairs.add((min(h, l), max(h, l)))
        for la, lb in pairs:
            for c in self.candidates(sec, la, lb):
                heapq.heappush(heap, (c[0], next(tie), 'L', la, lb, c))
        push_to_cuts(list(targets))
        # the lines of the cuts on the layer below, where they still fit
        for p in prev:
            ha = sec.nearest_boundary(p.a, max_radius=SAME_NEAR)
            if ha is None or ha[2] not in loops:
                continue
            if p.start_elem is None:
                hb = sec.nearest_boundary(p.b, max_radius=SAME_NEAR)
                if hb is None or hb[2] == ha[2] or hb[2] not in loops:
                    continue
                L = geom.dist(ha[1], hb[1])
                heapq.heappush(heap, (L - bonus, next(tie), 'L', ha[2], hb[2], (L, ha[1], ha[3], hb[1], hb[3])))
                continue
            best = None
            for cid in targets:
                for e0, e1 in geom.rect_edges(by_id[cid].corners()):
                    q, _, d2 = geom.closest_on_seg(p.b, e0, e1)
                    if d2 <= SAME_NEAR * SAME_NEAR and (best is None or d2 < best[0]):
                        best = (d2, cid, q, geom.normalize(geom.sub(e1, e0)))
            if best is not None:
                L = geom.dist(ha[1], best[2])
                heapq.heappush(heap, (L - bonus, next(tie), 'C', ha[2], best[1], (L, ha[1], ha[3], best[2], best[3])))

        new = []
        while heap and len({uf.find(l) for l in loops}) > 1:
            _, _, kind, x, y, cand = heapq.heappop(heap)
            if kind == 'L':
                la, lb = x, y
                _, pa, ea, pb, eb = cand
                if uf.find(la) == uf.find(lb) or not self.feasible(sec, cutset, pa, la, ea, pb, lb, eb):
                    continue
                cut = self.make_cut(self.ids(), sec, pa, ea, la, pb, eb, lb)
            else:
                h, t = x, by_id[y]
                _, pa, ea, pb, tdir = cand
                if uf.find(h) == uf.find(targets[y]) or not self._to_cut_ok(sec, cutset, h, ea, pa, t, pb, tdir):
                    continue
                cut = self._cut_to(self.ids(), sec, cutset, h, ea, pa, t, pb, tdir, targets[y])
            cutset.add(cut)
            uf.union(cut.la, cut.lb)
            new.append(cut)
            # later holes may end on this cut too
            by_id[cut.id] = cut
            targets[cut.id] = cut.la
            push_to_cuts([cut.id])
        return new

    def _to_cut(self, sec, h, c):
        """Shortest segment from hole loop h to the side of cut c:
        (length, pa, edge on h, pb, direction of the cut edge hit) or None."""
        edges = geom.rect_edges(c.corners())

        def on_rect(p):
            best = None
            for e0, e1 in edges:
                q, _, d2 = geom.closest_on_seg(p, e0, e1)
                if best is None or d2 < best[0]:
                    best = (d2, q, geom.normalize(geom.sub(e1, e0)))
            return best

        best = None
        for p, ei in sec.loop_sample(h, SAMPLES):
            hit = on_rect(p)
            for _ in range(2):
                back = nearest_on_loop(sec, hit[1], h)
                p, ei = back[1], back[3]
                hit = on_rect(p)
            L = geom.dist(p, hit[1])
            if best is None or L < best[0]:
                best = (L, p, ei, hit[1], hit[2])
        return best

    def _to_cut_ok(self, sec, cutset, h, ea, pa, c, pb, tdir):
        L = geom.dist(pa, pb)
        if L < TOL:
            return False
        d = geom.normalize(geom.sub(pb, pa))
        xa = junction_exempt(self.lw, self.w, d, sec.edge_dir(h, ea))
        xb = junction_exempt(self.lw, self.w, d, tdir)
        if xa is None or xb is None:
            return False
        mid = geom.lerp(pa, pb, 0.5)
        if not sec.in_material(mid) or cutset.contains(mid) or crosses_boundary(sec, pa, pb):
            return False
        own = {('L', h): (xa, L), ('C', c.id): (0.0, L - xb)}
        for oid in touching_cuts(cutset, c.id):
            own[('C', oid)] = (0.0, L - xb)
        if not rect_clear(sec, cutset, pa, pb, self.w, self.lw - TOL, own):
            return False
        # both walls must open into the hole and into the target cut (not e.g.
        # a slit ending at the corner of a pattern cut's tip)
        if overshoot_into_void(sec, None, pa, (-d[0], -d[1]), self.w, line_width=self.lw) is None:
            return False
        e = overshoot_into_void(sec, cutset, pb, d, self.w, line_width=self.lw)
        if e is None:
            return False
        # ... and still end there once extended: the extension a late wall needs
        # must not carry the other wall through a thin target cut into material
        end = geom.add(pb, geom.mul(d, e))
        for off in (-0.5 * self.w, 0.5 * self.w):
            q = geom.add(end, geom.mul(geom.perp(d), off))
            if sec.in_material(q) and not cutset.contains(q):
                return False
        return not self._splits_path(sec, cutset, pa, pb, self.w)

    def _cut_to(self, cid, sec, cutset, h, ea, pa, c, pb, tdir, root):
        d = geom.normalize(geom.sub(pb, pa))
        return Cut(cid, 'connect', pa, pb, self.w, la=h, lb=root, start_elem=('C', c.id),
                   ext_a=_ext(sec, None, pa, (-d[0], -d[1]), self.w, line_width=self.lw),
                   ext_b=_ext(sec, cutset, pb, d, self.w, line_width=self.lw))

    # ----- driver ---------------------------------------------------------------

    def plan(self, stack, planned, get_section, progress=None, pre_cuts=None, pre_unions=None, pre_roots=None):
        """Plan each layer on its own, bottom-up. Returns {layer: LayerPlan}.

        On every layer the holes the pattern cuts and their bridges (pre_cuts,
        pre_unions) leave unconnected get the shortest cuts that join them
        (connect). Nothing is carried over: a cut is only on the layers that
        need it, and ends where it is not needed any more. A cut like one on
        the layer below keeps that cut's id, so the two become one box."""
        plans = {}
        prev = []
        total = max(1, len(planned))
        for n, li in enumerate(planned):
            if progress is not None:
                progress(min(1.0, n / total))
            sec = get_section(li)
            plan = LayerPlan(li)
            plan.summary = sec.summary()
            plans[li] = plan
            if sec.is_empty:
                plan.issues.add(ISSUE_EMPTY)
                prev = []
                continue
            if sec.flags & {'ambiguous', 'open_wire'}:
                plan.issues.add(ISSUE_AMBIGUOUS)
            if len(sec.islands) > 1:
                plan.issues.add(ISSUE_ISLANDS)
            cutset = CutSet(sec.index.cell)
            uf = UnionFind(len(sec.loops))
            for c in (pre_cuts or {}).get(li, ()):
                cutset.add(c)
            for la, lb in (pre_unions or {}).get(li, ()):
                uf.union(la, lb)
            roots = (pre_roots or {}).get(li) or {}
            for isl in sec.islands:
                self.connect(sec, isl, cutset, uf, roots, prev)
                if len({uf.find(l) for l in isl.loop_ids}) > 1 and pre_cuts:
                    cutset = self._without_stubs(sec, isl, cutset, uf, roots, li, plan, prev)
                left = [h for h in isl.holes if uf.find(h) != uf.find(isl.outer)]
                if left:
                    plan.issues.add(ISSUE_NO_ROUTE)
                    plan.unjoined += [sec.loops[h].pts for h in left]
            plan.cuts = [c for c in cutset.cuts if c.kind == 'connect']
            _keep_ids(plan.cuts, prev)
            prev = plan.cuts
        return plans

    def _without_stubs(self, sec, island, cutset, uf, roots, li, plan, prev=()):
        """A hole of the island is still not connected: leave out short pattern
        pieces near it on this layer (connecting cuts come before the pattern)
        and route again. Returns the cut set to go on with: without those
        pieces if that connected more of the island, else as it was."""
        left = {l for l in island.loop_ids if uf.find(l) != uf.find(island.outer)}
        near = [sec.loops[h].bbox for h in left]
        stubs = {c.id for c in cutset.cuts if c.kind == 'struct' and c.length <= STUB * self.lw
                 and any(geom.bbox_dist(geom.bbox_of(c.corners()), b) <= STUB_NEAR for b in near)}
        if not stubs:
            return cutset
        trial = CutSet(sec.index.cell)
        for c in cutset.cuts:
            if c.id not in stubs:
                trial.add(c)
        trial_uf = UnionFind(len(sec.loops))
        for l in range(len(sec.loops)):
            trial_uf.union(l, uf.find(l))
        before = len({uf.find(l) for l in island.loop_ids})
        self.connect(sec, island, trial, trial_uf, roots, prev)
        if len({trial_uf.find(l) for l in island.loop_ids}) >= before:
            return cutset
        for l in range(len(sec.loops)):
            uf.union(l, trial_uf.find(l))
        self.dropped.setdefault(li, set()).update(stubs)
        for c in cutset.cuts:
            if c.id in stubs:      # where a piece is left out, the layer above it is a small flat roof
                note_roof(plan.issues, plan.roofs, c.length, geom.lerp(c.a, c.b, 0.5), c.width, self.lw)
        return trial


def _keep_ids(cuts, prev):
    """A cut that runs like one on the layer below (both ends within
    SAME_NEAR, same direction) takes that cut's id, so build_boxes joins the
    two layers into one box (fewer booleans). Only the id changes."""
    free = list(prev)
    renamed = {}
    for c in cuts:
        best = None
        for p in free:
            if geom.dot(p.dir, c.dir) <= 0 or geom.angle_between_dirs(p.dir, c.dir) > SAME_ANGLE:
                continue
            d = max(geom.dist(p.a, c.a), geom.dist(p.b, c.b))
            if d <= SAME_NEAR and (best is None or d < best[0]):
                best = (d, p)
        if best is not None:
            free.remove(best[1])
            renamed[c.id] = best[1].id
    for c in cuts:
        c.id = renamed.get(c.id, c.id)
        if c.start_elem is not None and c.start_elem[0] == 'C' and c.start_elem[1] in renamed:
            c.start_elem = ('C', renamed[c.start_elem[1]])
