"""Pattern cuts as connectors ("bridges").

A structural slot stops one line width + 0.1 mm short of the element it
faces (a hole, the outer boundary or another slot). Extending it across that
stop-short land makes it touch both elements, so it joins them into one
contour, the job a separate connecting slit would otherwise do.

Per layer, bridges are chosen like a spanning tree over the loops (union-find):
a bridge is only used where it joins two parts that are not yet connected, so
no cycle (and no cut-off island) is created. Layers are processed top-down so
a bridge can prefer the slot that was bridged in the layer above, which keeps
the extension self-supporting; a different slot may be used in any layer.
Holes no slot can bridge are left for the ordinary connecting-slit planner.
"""
from . import geom
from .cuts import Cut, CutSet, rect_clear, roof_ok, roof_unsupported, touching_cuts, overshoot_into_void
from .planner import UnionFind, note_roof
from . import vasepath
from .section import TOL

OVERLAP = 0.05   # mm, a bridge overlaps its slot so the two form one opening


def _root_loop(cut, by_id, guard=64):
    """Loop a struct slot is attached to (following slots started from slots)."""
    c = cut
    for _ in range(guard):
        if c.start_elem is None:
            return None
        kind, eid = c.start_elem
        if kind == 'L':
            return eid
        c = by_id.get(eid)
        if c is None:
            return None
    return None


def root_loops(cuts):
    """{cut id: loop it is attached to} for pattern cuts and their bridges."""
    by_id = {c.id: c for c in cuts if c.kind == 'struct'}
    return {c.id: _root_loop(by_id.get(c.id, c), by_id) for c in cuts}


def _far_loop(cut, by_id):
    key, _ = cut.far
    if key[0] == 'L':
        return key[1]
    other = by_id.get(key[1])
    return _root_loop(other, by_id) if other is not None else None


class BridgePlanner:
    def __init__(self, settings):
        self.s = settings
        self.lw = settings.line_width
        self.issues = {}     # layer -> set of warning issues
        self.roofs = {}      # layer -> flat cut roofs [(length mm, (x, y))] (see planner.note_roof)
        self.unions = {}     # layer -> [(loop, loop)] joined by bridges

    def _make(self, slot, sec, cutset):
        d = slot.dir
        a = geom.sub(slot.b, geom.mul(d, OVERLAP))
        b = slot.far[1]
        if geom.dot(geom.sub(b, a), d) <= OVERLAP:
            return None
        ext_b = overshoot_into_void(sec, cutset, b, d, slot.width, line_width=self.lw)
        if ext_b is None:
            return None     # would open into its target with only one wall
        return Cut(slot.id, 'bridge', a, b, slot.width, start_elem=('C', slot.id), line=slot.line,
                   ext_a=0.0, ext_b=ext_b, shear=slot.shear, z=slot.z)

    def _joins(self, sec, fps, br, base, state=None):
        """A bridge must join exactly two loops (one hole fewer), cut off no
        piece, add no split to the slicer's wall path (vasepath.no_new_split)
        and not make the slicer drop a strip of the part's skin.
        base: (material, wall path) counts before it; state: the layer's
        vasepath.WallState. Returns (ok, counts after, state to commit)."""
        if base is None:
            return True, base, None
        fp = vasepath.footprint(br)
        mat0, wall0 = base

        def accept(counts):
            mat, wall = counts
            return mat == (mat0[0], mat0[1] - 1) and vasepath.no_new_split(mat, wall, mat0, wall0)
        trial = None
        if state is not None:
            ok, counts, trial = state.check([fp], accept)
        else:
            counts = vasepath.analyse(sec, fps + [fp], self.lw)
            ok = accept(counts)
        ok = ok and not vasepath.loses_skin(sec, fps, [fp], self.lw)
        return ok, counts, trial

    def _geometry_ok(self, sec, cutset, br, slot):
        """The bridge only touches its own slot and the element it faces."""
        mid = geom.lerp(br.a, br.b, 0.5)
        if not sec.in_material(mid):
            return False
        allowed = {('C', slot.id)} | {('C', i) for i in touching_cuts(cutset, slot.id)}
        # Crossing partners (same start element, same direction) and their
        # fillers: a thin gap to them is harmless, the slicer just merges two
        # cuts that already share their start.
        d = slot.dir
        for c in cutset.cuts:
            if c.id != slot.id and c.start_elem == slot.start_elem and c.kind == 'struct' \
                    and geom.dot(c.dir, d) > 0.999:
                allowed.add(('C', c.id))
                allowed |= {('C', i) for i in touching_cuts(cutset, c.id)}
        key = slot.far[0]
        allowed.add(key)
        if key[0] == 'C' and key[1] in cutset.by_id:
            allowed |= {('C', i) for i in touching_cuts(cutset, key[1])}
        # Everything else keeps a full line width, like every cut: the slicer
        # drops thinner material, which would act as an extra connection.
        # Coming close to the element the bridge opens into is harmless (on a
        # round hole one corner gets there before the centreline does); it only
        # must not seal off a sliver against it.
        if not rect_clear(sec, cutset, br.a, br.b, br.width, self.lw - TOL, ignore=allowed):
            return False
        return key[0] != 'L' or self._no_sealed_sliver(sec, br, key[1])

    def _no_sealed_sliver(self, sec, br, loop_id):
        """Walking along each long edge towards the far end, once an edge is
        within a line width of the target loop (or past it) it stays there."""
        d = geom.normalize(geom.sub(br.b, br.a))
        n = geom.perp(d)
        L = geom.dist(br.a, br.b)
        count = max(4, int(L / 0.05))
        for off in (br.width * 0.5, -br.width * 0.5):
            near = False
            for i in range(count + 1):
                p = geom.add(geom.add(br.a, geom.mul(d, L * i / count)), geom.mul(n, off))
                close = not sec.in_material(p) or \
                    sec.nearest_boundary(p, loop_id=loop_id, max_radius=self.lw - TOL) is not None
                if close:
                    near = True
                elif near:
                    return False
        return True

    def plan(self, stack, layers, get_section, struct_plans, progress=None):
        """Returns {layer: [bridge cuts]} for the given layers (top-down)."""
        out = {li: [] for li in layers}
        above = None   # (layer, section, cutset incl. bridges, bridged slot ids)
        total = max(1, len(layers))
        for n, li in enumerate(reversed(layers)):
            if progress is not None:
                progress(n / total)
            sec = get_section(li)
            slots = struct_plans.get(li, [])
            if sec.is_empty or not slots:
                above = None
                continue
            by_id = {c.id: c for c in slots}
            cutset = CutSet(sec.index.cell)
            fps = []
            for c in slots:
                cutset.add(c)
                fps.append(vasepath.footprint(c))
            # (material, slicer wall path) counts so far, kept up to date bridge by bridge
            state = vasepath.WallState(sec, fps, self.lw) if vasepath.available() else None
            base = state.counts if state is not None else None
            uf = UnionFind(len(sec.loops))
            r = self.s.overhang_step(stack.dz(above[0])) if above is not None else None
            prev_ids = above[3] if above is not None else set()

            cands = []
            for c in slots:
                if c.far is None or c.line is None or c.line < 0:
                    continue
                ra, rb = _root_loop(c, by_id), _far_loop(c, by_id)
                if ra is None or rb is None or ra == rb:
                    continue
                if sec.loops[ra].island != sec.loops[rb].island:
                    continue
                br = self._make(c, sec, cutset)
                if br is None:
                    continue
                cands.append((0 if c.id in prev_ids else 1, geom.dist(br.a, br.b), c, br, ra, rb))
            cands.sort(key=lambda t: (t[0], t[1]))

            chosen, fallback = [], []
            for cont, _, c, br, ra, rb in cands:
                if uf.find(ra) == uf.find(rb) or not self._geometry_ok(sec, cutset, br, c):
                    continue
                # a bridge no wider than a line may end with a flat top
                thin = br.width <= self.lw + TOL
                ok, mat, trial = self._joins(sec, fps, br, base, state)
                if not ok:
                    continue   # would cut off a piece or split the slicer's wall path
                roof = thin or cont == 0 or above is None or roof_ok(br.a, br.b, br.width, above[1], above[2], r)
                if not roof:
                    fallback.append((c, br, ra, rb))
                    continue
                uf.union(ra, rb)
                chosen.append((br, ra, rb))
                cutset.add(br)
                fps.append(vasepath.footprint(br))
                base = mat
                if trial is not None:
                    state.commit(trial)
                if cont != 0 and above is not None and not thin:
                    # The bridge moved to another slot: its short land (one line
                    # width + 0.1 mm) has material directly above, flatter than
                    # the overhang limit; reported only if long (note_roof).
                    note_roof(self.issues.setdefault(li, set()), self.roofs.setdefault(li, []),
                              geom.dist(br.a, br.b), geom.lerp(br.a, br.b, 0.5), br.width, self.lw)
            # Parts no self-supporting bridge could join: accept a bridge whose
            # small land roof exceeds the overhang limit (reported as a warning)
            # rather than adding a separate slit.
            for c, br, ra, rb in fallback:
                if uf.find(ra) == uf.find(rb) or not self._geometry_ok(sec, cutset, br, c):
                    continue
                ok, mat, trial = self._joins(sec, fps, br, base, state)
                if not ok:
                    continue
                uf.union(ra, rb)
                chosen.append((br, ra, rb))
                cutset.add(br)
                fps.append(vasepath.footprint(br))
                base = mat
                if trial is not None:
                    state.commit(trial)
                note_roof(self.issues.setdefault(li, set()), self.roofs.setdefault(li, []),
                          *roof_unsupported(br.a, br.b, br.width, above[1], above[2], r), br.width, self.lw)

            out[li] = [br for br, _, _ in chosen]
            self.unions[li] = [(ra, rb) for _, ra, rb in chosen]
            above = (li, sec, cutset, {br.id for br in out[li]})
        return out
