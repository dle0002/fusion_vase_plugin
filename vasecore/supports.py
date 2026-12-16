"""Support ribs under overhangs picked in the report.

Vase mode prints only the wall, so a wall that starts over the unprinted
inside of the part (a hole that starts or widens going up, a slit starting
in thin air) is printed into the air. A rib is a blind slot cut in the
layers just below such an overhang: it ends one layer below it and passes
under its wall, so the rib's own wall holds the overhang there. Ribs are
placed so that no stretch of the overhang's wall over nothing is longer than
SUPPORT_SPAN, and grow in at the overhang limit like a slit's lead-in (one
overhang step longer per layer going up) from the nearest wall: a hole, the
outer surface (a new opening on the outside, counted OUTER_PENALTY longer) or
another cut. This works for any overhang with the part below it: a hole
starting or widening, a slit starting in thin air, a recess in the outer
surface growing going up. An overhang with nothing but air below it (the
outside leaning out, a hole closing fast) cannot be held by a cut.
"""
import math

from . import geom, vasepath
from .cuts import Cut, CutSet, rect_clear, crosses_boundary, junction_exempt, touching_cuts
from .planner import ConnectPlanner, LayerPlan, nearest_on_loop, _ext
from .section import TOL

SUPPORT_SPAN = vasepath.OVERHANG_BRIDGE   # mm: longest stretch of an overhang's wall left over nothing
MATCH = 1.5            # mm: a stretch over nothing belongs to a picked overhang this close to one of its spots
MAX_RIB = 20.0         # mm: longest rib
ROOTS = 6              # nearest walls tried per rib
OUTER_PENALTY = 2.0    # mm: a rib from the outer surface (a new opening outside) counts this much longer
REACH_PAST = 1.0       # line widths a rib's tip reaches past the overhang's toolpath (at least half)
GROWING = ('support',)  # cuts whose length changes layer by layer
LEAD_SHRINK = 0.05     # mm: steps the top of a rib may retreat by where it does not fit

# What happened at a rib point (SupportPlanner.log), in plain words
PLACED = 'placed'
WHY = {
    PLACED: 'rib placed',
    'air_below': 'air below: the layer below has no part under this point (the part steps outwards, or a hole '
                 'closes faster than the overhang limit). A cut only removes material, so no rib can hold it; '
                 'only a change in the model helps (e.g. a 45° chamfer under the step).',
    'in_cut_below': 'the point lies in a cut on the layer below (nothing printed there to grow a rib under)',
    'no_wall': f'no wall (hole, outer surface or cut) within {MAX_RIB:g} mm on the layer below to grow a rib from',
    'zero_length': 'the point lies on the wall the rib would grow from',
    'too_long': f'the rib from the nearest walls would be longer than {MAX_RIB:g} mm',
    'no_anchor': 'the wall the rib would grow from is not there on the layer below',
    'blocked': 'the rib does not fit: it would leave material thinner than a line width beside it, cross a '
               'surface, or split the wall',
    'start_over_nothing': f'the rib would itself start with more than {SUPPORT_SPAN:g} mm over nothing (too '
                          'few layers below to grow in at the overhang limit)',
    'no_stretch': 'no wall printed over nothing found near the picked spots on this layer in the planner\'s '
                  f'slice (spots are matched within {MATCH:g} mm; the planner\'s slice of the part may differ '
                  'slightly from the exported mesh)',
    'short': f'the stretches over nothing here are at most {SUPPORT_SPAN:g} mm long: no rib needed',
    'empty': 'the layer or the layer below is empty in the planner\'s slice',
    'out_of_range': 'not a spiral layer with a layer below it (solid bottom layers, the first spiral layer or '
                    'above the top)',
}


def log_text(log, stack, to_world=None):
    """The support log (SupportPlanner.log) as text, one line per entry:
    layer, position (world mm with to_world, else local), outcome, details."""
    lines = ['Vase Contour support log: what happened at each rib point under the picked overhangs',
             'A rib point is placed every 5 mm along a stretch of wall printed over nothing; a rib (a blind slot',
             'grown in from a wall below at the overhang limit) under it holds the wall there.', '']
    for li, pt, code, detail in log:
        where = ''
        if pt is not None:
            z = stack.mids[li]
            p = to_world(pt[0], pt[1], z) if to_world is not None else (pt[0], pt[1], z)
            where = f' at ({p[0]:.1f}, {p[1]:.1f}, {p[2]:.1f}) mm {"world" if to_world is not None else "local"}'
        layer = f'layer {li + 1}' if li is not None else 'all'
        lines.append(f'{layer}{where}: [{code}] {detail}')
    return '\n'.join(lines) + '\n'


def _on_rect(c, p):
    """(distance, point, edge direction) of the point of cut c's outline nearest p."""
    best = None
    for e0, e1 in geom.rect_edges(c.corners()):
        q, _, d2 = geom.closest_on_seg(p, e0, e1)
        if best is None or d2 < best[0]:
            best = (d2, q, geom.normalize(geom.sub(e1, e0)))
    return math.sqrt(best[0]), best[1], best[2]


def _length(pts):
    return sum(geom.dist(pts[i], pts[i + 1]) for i in range(len(pts) - 1))


def spots_along(pts, closed, span):
    """Points on a polyline so no stretch between them (or the polyline's
    ends, which are held already unless it is closed) is longer than span."""
    total = _length(pts)
    if total <= span:
        return []
    n = int(math.ceil(total / span))
    at = [(k + 0.5) * total / n for k in range(n)] if closed else [k * total / n for k in range(1, n)]
    out, run, i = [], 0.0, 0
    for s in at:
        while i < len(pts) - 2 and run + geom.dist(pts[i], pts[i + 1]) < s:
            run += geom.dist(pts[i], pts[i + 1])
            i += 1
        seg = geom.dist(pts[i], pts[i + 1])
        out.append(geom.lerp(pts[i], pts[i + 1], 0.0 if seg <= 0.0 else min(1.0, (s - run) / seg)))
    return out


class SupportPlanner(ConnectPlanner):
    """Adds ribs (cuts of kind 'support', connecting-slit width) to the
    plans of the layers below the picked overhangs."""

    def __init__(self, settings, ids):
        super().__init__(settings, ids)
        self.ribs = 0
        # per picked layer: (layer, stretches, rib points, points held, longest stretch left mm,
        # {outcome code: number of rib points} (WHY has the wording))
        self.notes = []
        # what happened, for the support log: [(layer, (x, y) local mm or None, code, detail)]
        self.log = []
        self._why = None        # why the last _grow found no rib

    @staticmethod
    def _governing(k, keys):
        return max((j for j in keys if j <= k), default=None)

    def _cuts_at(self, k, plans, pre_cuts, sec):
        """All cuts on layer k: the cuts of the plan in force there and the pattern cuts."""
        cutset = CutSet(sec.index.cell)
        g = self._governing(k, plans)
        for c in (plans[g].cuts if g is not None else ()):
            cutset.add(c)
        if pre_cuts:
            g = k if k in pre_cuts else self._governing(k, pre_cuts)
            for c in (pre_cuts.get(g) or ()):
                cutset.add(c)
        return cutset

    def _plan_at(self, k, plans, get_section):
        """The plan of layer k, made from the plan in force there if k had none of its own."""
        if k not in plans:
            g = self._governing(k, plans)
            lp = LayerPlan(k)
            lp.summary = get_section(k).summary()
            if g is not None:
                lp.cuts = list(plans[g].cuts)
                lp.issues = set(plans[g].issues)
            plans[k] = lp
        return plans[k]

    def support(self, result, get_section, targets, progress=None):
        """targets: [{'kind': ..., 'members': [[layer, x, y], ...]}] - the
        picked overhangs, each by its pieces (layer and a point on it)."""
        stack = result.stack
        spots = {}
        for t in targets:
            for li, x, y in t.get('members', ()):
                spots.setdefault(int(li), []).append((float(x), float(y)))
        kinds = sorted({t.get('kind', '?') for t in targets})
        self.log.append((None, None, 'picked', f'{len(targets)} overhang(s) picked ({", ".join(kinds)}), '
                                               f'{sum(len(v) for v in spots.values())} spot(s) on '
                                               f'{len(spots)} layer(s): {", ".join(str(li + 1) for li in sorted(spots))}'))
        pre = self._pattern_cuts(result)
        layers = sorted(li for li in spots if stack.first_spiral < li < len(stack))
        for li in sorted(set(spots) - set(layers)):
            self.log.append((li, None, 'out_of_range', WHY['out_of_range']))
        for n, li in enumerate(layers):
            if progress is not None:
                progress(n / max(1, len(layers)))
            self._support_layer(li, spots[li], stack, result.connect, pre, get_section)

    def _pattern_cuts(self, result):
        """{layer: pattern cuts and their connectors} on every layer they change."""
        def at(values, k):
            g = self._governing(k, values)
            return list(values.get(g) or ()) if g is not None else []
        return {k: at(result.struct, k) + at(result.bridges, k) for k in sorted(set(result.struct) | set(result.bridges))}

    def _support_layer(self, li, spots, stack, plans, pre, get_section):
        sec, below = get_section(li), get_section(li - 1)
        if sec.is_empty or below.is_empty:
            self.log.append((li, None, 'empty', WHY['empty']))
            self.notes.append((li, 0, 0, 0, 0.0, {'empty': 1}))
            return
        r = self.s.overhang_step(stack.dz(li))
        stretches = self.stretches(li, sec, below, r, plans, pre, spots)
        lengths = ', '.join(f'{_length(p):.1f}' + (' (whole loop)' if closed else '') for p, closed in stretches)
        self.log.append((li, None, 'stretches', f'{len(spots)} picked spot(s); {len(stretches)} stretch(es) over '
                                                f'nothing found near them' + (f', mm: {lengths}' if lengths else '')))
        points = [q for pts, closed in stretches for q in spots_along(pts, closed, SUPPORT_SPAN)]
        outcomes = {}
        if not stretches:
            outcomes['no_stretch'] = 1
            self.log.append((li, spots[0], 'no_stretch', WHY['no_stretch']))
        elif not points:
            outcomes['short'] = 1
            self.log.append((li, None, 'short', WHY['short']))
        for q in points:
            code, detail = self._rib(q, li, stack, plans, pre, get_section)
            outcomes[code] = outcomes.get(code, 0) + 1
            self.log.append((li, q, code, detail))
        held = outcomes.get(PLACED, 0)
        left = self.stretches(li, sec, below, r, plans, pre, spots) if held else stretches
        longest = max((_length(p) for p, _ in left), default=0.0)
        self.log.append((li, None, 'result', f'{held} of {len(points)} rib(s) placed; longest stretch left over '
                                             f'nothing {longest:.1f} mm'))
        self.notes.append((li, len(stretches), len(points), held, longest, outcomes))

    def stretches(self, li, sec, below, r, plans, pre, spots):
        """The stretches of layer li's toolpath printed over nothing near the
        spots: [(polyline in mm, closed)] (closed: a whole loop, e.g. a hole
        starting)."""
        fp = [vasepath.footprint(c) for c in self._cuts_at(li, plans, pre, sec).cuts]
        fp_below = [vasepath.footprint(c) for c in self._cuts_at(li - 1, plans, pre, below).cuts]
        mat = vasepath._material(sec, fp)
        band_below = vasepath.wall_band(vasepath._material(below, fp_below), self.lw)
        region = vasepath._unsupported_region(vasepath.wall_band(mat, self.lw), band_below, r)
        if not region:
            return []
        red = vasepath._open_clip(vasepath._toolpath(mat, self.lw), vasepath._offset(region, 0.5 * self.lw))
        out = []
        for pts in vasepath._mm_paths(red, closed=False):
            if any(geom.dist(s, p) <= MATCH for s in spots for p in pts):
                out.append((pts, geom.dist(pts[0], pts[-1]) <= self.lw))
        return out

    # ----- one rib ----------------------------------------------------------------

    def _rib(self, q, li, stack, plans, pre, get_section):
        """Place a rib ending on layer li - 1 that passes under point q of
        layer li's toolpath. Returns (code, detail): PLACED, or why not (WHY)."""
        below = get_section(li - 1)
        if not below.in_material(q):
            return 'air_below', WHY['air_below']        # no cut can hold it
        cutset = self._cuts_at(li - 1, plans, pre, below)
        if cutset.contains(q):
            return 'in_cut_below', WHY['in_cut_below']
        old = self._ended_rib(q, li, plans)
        roots = []
        if old is not None:
            roots.append((0.0, 'C' if old.start_elem else 'L', old))
        for lid in range(len(below.loops)):
            hit = nearest_on_loop(below, q, lid)
            if hit[0] <= MAX_RIB:
                roots.append((hit[0] + (OUTER_PENALTY if below.loops[lid].is_outer else 0.0), 'L', hit))
        for c in cutset.cuts:
            # not from cuts whose length changes layer by layer (ribs, lead-ins,
            # tapers): the rib would slide along them
            if c.kind in GROWING:
                continue
            hit = _on_rect(c, q)
            if hit[0] <= MAX_RIB:
                roots.append((hit[0], 'C', (c, hit[1], hit[2])))
        roots.sort(key=lambda t: t[0])
        if not roots:
            return 'no_wall', WHY['no_wall']
        # the nearest root whose rib grows in completely; else the one whose
        # rib starts shortest (at most SUPPORT_SPAN over nothing)
        best = None
        tried = []          # (root description, why it gave no rib)
        for dist, tag, root in roots[:ROOTS + (old is not None)]:
            got = self._grow(q, tag, root, li, stack, plans, pre, get_section, old)
            if got is not None and (best is None or got[1] < best[1][1]):
                best = (root, got)
                if got[1] <= TOL:
                    break
            elif got is None:
                tried.append((self._root_text(tag, root, old, below), dist, self._why))
        if best is not None:
            root, (ribs, start) = best
            cid = old.id if old is not None and root is old else self.ids()
            self._plan_at(li, plans, get_section)        # the rib stops below layer li
            for k, cut in ribs:
                cut.id = cid
                self._plan_at(k, plans, get_section).cuts.append(cut)
            if cid != (old.id if old is not None else None):
                self.ribs += 1
            top = ribs[0][1]
            return PLACED, (f'rib #{cid} from the {self._root_text("C" if top.start_elem else "L", root, old, below)}, '
                            f'{top.length:.1f} mm long on layer {ribs[0][0] + 1}, on layers {ribs[-1][0] + 1}–'
                            f'{ribs[0][0] + 1}' + (f'; its first layer hangs {start:.1f} mm over nothing'
                                                   if start > TOL else '; grows in completely'))
        # the most common reason among the walls tried, and each one
        codes = [w for _, _, w in tried if w]
        code = max(set(codes), key=codes.count) if codes else 'blocked'
        detail = WHY[code] + ' Tried: ' + '; '.join(f'{what} ({d:.1f} mm away): {WHY.get(w, w)}'
                                                     for what, d, w in tried)
        return code, detail

    @staticmethod
    def _root_text(tag, root, old, below):
        """What a rib grows from, in words."""
        if old is not None and root is old:
            return f'rib #{old.id} of the layer below (continued)'
        if tag == 'L':
            lid = root[2] if isinstance(root, tuple) else None
            if lid is not None and lid < len(below.loops):
                return 'outer surface' if below.loops[lid].is_outer else 'wall of a hole'
            return 'wall'
        c = root[0] if isinstance(root, tuple) else root
        kind = getattr(c, 'kind', '')
        return {'struct': 'pattern cut', 'bridge': 'pattern connector', 'connect': 'connecting cut'}.get(
            kind, 'cut') + (f' #{c.id}' if hasattr(c, 'id') else '')

    def _ended_rib(self, q, li, plans):
        """A rib placed for the layer below (ending on layer li - 2) whose tip
        is near q: continued one layer up, e.g. under a hole widening layer
        after layer, instead of starting another next to it."""
        if li - 2 not in plans:
            return None
        here = {c.id for c in plans[self._governing(li - 1, plans)].cuts if c.kind == 'support'}
        best = None
        for c in plans[li - 2].cuts:
            if c.kind == 'support' and c.id not in here:
                d = geom.dist(c.b, q)
                if d <= 0.5 * SUPPORT_SPAN and (best is None or d < best[0]):
                    best = (d, c)
        return best[1] if best else None

    def _grow(self, q, tag, root, li, stack, plans, pre, get_section, old):
        """The rib on layers li - 1 and below: [(layer, Cut)], longest on
        top, one overhang step shorter per layer going down; None where it
        does not fit or would itself start with more than SUPPORT_SPAN over
        nothing; with the length its first layer hangs over nothing (0 when it
        grows in completely). A continued rib (root is `old`) is placed on
        layer li - 1 only."""
        continued = old is not None and root is old
        if continued:
            p0 = old.a
            tag = 'C' if old.start_elem else 'L'
        else:
            p0 = root[1]
        self._why = None
        if geom.dist(p0, q) < TOL:
            self._why = 'zero_length'
            return None
        d = geom.normalize(geom.sub(q, p0))
        least = geom.dist(p0, q) + 0.5 * self.lw
        length = geom.dist(p0, q) + REACH_PAST * self.lw
        if length > MAX_RIB:
            self._why = 'too_long'
            return None
        outer = None
        if tag == 'L':
            outer = old.exterior if continued else get_section(li - 1).loops[root[2]].is_outer
        root_cut = root[0] if tag == 'C' and not continued else None
        if continued and tag == 'C':
            root_cut = old.start_elem
        ribs, k, top = [], li - 1, True
        while k >= stack.first_spiral:
            sec = get_section(k)
            r = self.s.overhang_step(stack.dz(k + 1))
            cutset = self._cuts_at(k, plans, pre, sec)
            hit = self._anchor(sec, cutset, p0, tag, outer, root_cut, r)
            if hit is None:
                if top:
                    self._why = 'no_anchor'
                break
            cut = None
            n = length
            while cut is None and n > TOL and (not top or n >= least - TOL):
                cut = self._rib_cut(sec, cutset, hit, tag, d, n)
                n -= LEAD_SHRINK
                if not top:
                    break
            if cut is None:
                if top:
                    self._why = 'blocked'
                break
            ribs.append((k, cut))
            if continued:
                return ribs, 0.0
            p0, length, k, top = cut.a, cut.length - r, k - 1, False
            if length <= TOL:
                return ribs, 0.0
        if not ribs:
            self._why = self._why or 'no_anchor'
            return None
        # below the first spiral layer the part is printed solid; else the
        # rib's first layer hangs over nothing by its length (SUPPORT_SPAN at most)
        start = 0.0 if k < stack.first_spiral else ribs[-1][1].length
        if start > SUPPORT_SPAN:
            self._why = 'start_over_nothing'
            return None
        return ribs, start

    def _anchor(self, sec, cutset, p, tag, outer, root_cut, r):
        """Where the rib starts on this layer: ('L', boundary hit) on a loop of
        the same kind (outer or hole), or ('C', cut, point, edge direction) on
        the same cut, near p; None if it is not there."""
        reach = max(3.0 * r, 1.0)
        if tag == 'L':
            hit = sec.nearest_boundary(p, max_radius=reach)
            if hit is None or (outer is not None and sec.loops[hit[2]].is_outer != outer):
                return None
            return ('L', hit)
        c = cutset.by_id.get(root_cut.id if hasattr(root_cut, 'id') else root_cut)
        if c is None:
            return None
        dist, pt, edir = _on_rect(c, p)
        return ('C', c, pt, edir) if dist <= reach else None

    def _rib_cut(self, sec, cutset, hit, tag, d, n):
        """A rib of length n from the anchor along d, or None where it does not fit."""
        a2 = hit[1][1] if tag == 'L' else hit[2]
        b2 = geom.add(a2, geom.mul(d, n))
        if not sec.in_material(geom.lerp(a2, b2, 0.5)) or crosses_boundary(sec, a2, b2):
            return None
        if tag == 'L':
            la = hit[1][2]
            x = junction_exempt(self.lw, self.w, d, sec.edge_dir(la, hit[1][3]))
            own = {('L', la): (x, n)} if x is not None else None
            start = None
        else:
            c = hit[1]
            x = junction_exempt(self.lw, self.w, d, hit[3])
            own = None
            if x is not None:
                own = {('C', c.id): (x, n)}
                for oid in touching_cuts(cutset, c.id):
                    own[('C', oid)] = (x, n)
            la, start = None, c.id
        if own is None or not rect_clear(sec, cutset, a2, b2, self.w, self.lw - TOL, own) \
                or self._splits_path(sec, cutset, a2, b2, self.w, tip=True):
            return None
        ext_a = _ext(sec, cutset if tag == 'C' else None, a2, (-d[0], -d[1]), self.w, self.lw)
        return Cut(0, 'support', a2, b2, self.w, la=la, start_elem=start, ext_a=ext_a, ext_b=0.0,
                   exterior=(la is not None and la == sec.islands[sec.loops[la].island].outer))
