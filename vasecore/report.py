"""The report: status, what Bambu Studio would leave out (layer by layer, with
where), what the planner could not do, and the cuts made."""
import math

from . import geom
from .pipeline import expand_to_layers
from .planner import ISSUE_TEXT
from .structural import REASON_SHORT
from .params import TWIST_BOTH
from .vasepath import OVERHANG_BRIDGE

STATUS_PASS = 'Vase check passed'
STATUS_REVIEW = 'Needs review'

# What Bambu would do on a layer (bambu_check finding kinds), in a few words
REASON_TEXT = dict(ISSUE_TEXT)
REASON_TEXT.update({
    'island': 'a separate piece is dropped (vase mode keeps only the largest island)',
    'hole': 'a hole is filled (not joined to the outline): its wall is missing',
    'neck': 'the wall splits at a neck: a piece of the part is left out',
    'closed_slot': 'a closed slot is filled (a cut reaching nothing; harmless)',
    'empty': 'nothing sliced on this layer',
    'boolean': 'Fusion could not make a cut',
    REASON_SHORT: 'segment shorter than two line widths',
})

# Why an internal feature is not joined on a layer (a bambu_check 'hole', explained by explain_holes)
HOLE_NO_CUT = 'hole_no_cut'
HOLE_CUT_FAILED = 'hole_cut_failed'
HOLE_CUT_CLOSED = 'hole_cut_closed'
HOLE_UNPLANNED = 'hole_unplanned'
REASON_TEXT.update({
    HOLE_NO_CUT: 'an internal feature is not joined: no cut could be planned to it on this layer',
    HOLE_CUT_FAILED: 'an internal feature is not joined: its cut was planned, but Fusion could not make it',
    HOLE_CUT_CLOSED: 'an internal feature is not joined: its cut was made, but Bambu still sees it closed',
    HOLE_UNPLANNED: 'an internal feature is not joined: the planner did not see it on this layer, so no cut '
                    'was planned',
})
CUT_NAMES = {'connect': 'connecting cut', 'bridge': 'pattern cut extended into a hole',
             'struct': 'lattice / spoke cut', 'support': 'support rib'}
TOUCH = 0.05             # mm: a cut this close to a filled feature counts as reaching it
FINDINGS_LISTED = 3      # findings written per range in the text report


def format_seconds(seconds):
    """'42.3 s', or '12 min 05 s' from one minute on."""
    if round(seconds, 1) < 60.0:
        return f'{seconds:.1f} s'
    m, s = divmod(int(round(seconds)), 60)
    return f'{m} min {s:02d} s'


def _intervals(items):
    """Group consecutive (layer, key) pairs with equal keys: [(first, last, key)]."""
    out = []
    for li, key in items:
        if out and out[-1][1] == li - 1 and out[-1][2] == key:
            out[-1] = (out[-1][0], li, key)
        else:
            out.append((li, li, key))
    return out


def _zrange(stack, a, b):
    layers = f'layer {a + 1}' if a == b else f'layers {a + 1}–{b + 1}'
    return f'{layers} (z {stack.bands[a][0]:.2f}–{stack.bands[b][1]:.2f} mm)'


def _where(f, to_world):
    x, y = f['at']
    pos = to_world(x, y, f['z']) if to_world is not None else (x, y, f['z'])
    return f'({pos[0] + 0.0:.1f}, {pos[1] + 0.0:.1f}, {pos[2] + 0.0:.1f}) mm {"world" if to_world is not None else "local"}'


def _finding_lines(findings, a, b, to_world, minor):
    """Text lines for the findings of the first layer of a..b that has any; and the first as a short text."""
    li = next((k for k in range(a, b + 1) if any(f['minor'] == minor for f in findings.get(k, ()))), None)
    if li is None:
        return [], None
    items = [f for f in findings[li] if f['minor'] == minor]
    lines = [f'      - layer {li + 1}: {f["title"]}, at {_where(f, to_world)}. {f["cause"]}'
             for f in items[:FINDINGS_LISTED]]
    if len(items) > FINDINGS_LISTED:
        lines.append(f'      - ... and {len(items) - FINDINGS_LISTED} more on this layer (see the report page)')
    return lines, f'{items[0]["title"]}, at {_where(items[0], to_world)}'


OVERHANG_JOIN = 3.0       # mm: pieces in consecutive layers this close are one overhang
OVERHANG_LINES = 60       # most overhang ranges listed in the report (and on the page)
INTERNAL_KINDS = ('internal feature', 'connecting cut')     # the overhangs that matter most


def is_long(r):
    """An overhang range (from overhang_ranges) longer than OVERHANG_BRIDGE."""
    return r[3] > OVERHANG_BRIDGE


def overhang_ranges(items):
    """Group overhang pieces (vasepath.OverhangTracker items) into ranges:
    consecutive layers, same kind, positions within OVERHANG_JOIN mm.
    Returns [(first layer, last layer, kind, longest mm, (x, y) of the longest,
    layer of the longest, [(layer, (x, y)) of every piece])]."""
    groups = []    # [first, last, kind, longest, point, last point, layer of the longest, pieces]
    for li, kind, length, _, pt in sorted(items, key=lambda it: it[0]):
        for g in groups:
            if g[2] == kind and g[1] in (li - 1, li) and                     (pt[0] - g[5][0]) ** 2 + (pt[1] - g[5][1]) ** 2 <= OVERHANG_JOIN ** 2:
                g[1], g[5] = li, pt
                g[7].append((li, pt))
                if length > g[3]:
                    g[3], g[4], g[6] = length, pt, li
                break
        else:
            groups.append([li, li, kind, length, pt, pt, li, [(li, pt)]])
    return [(g[0], g[1], g[2], g[3], g[4], g[6], g[7]) for g in groups]


def _overlaps(poly, others, grow=TOUCH):
    """Does polygon `poly` (mm), grown by `grow`, overlap any of `others`?"""
    import pyclipper
    from . import vasepath
    grown = vasepath._offset([vasepath._ints(poly)], grow)
    return any(vasepath._clip(grown, [vasepath._ints(o)], pyclipper.CT_INTERSECTION) for o in others)


def explain_holes(findings, plan, failures, settings):
    """Say for every internal feature Bambu fills (bambu_check kind 'hole')
    why it is not joined on its layer, from the plan and the cuts made: no cut
    could be planned to it (the planner's unjoined holes), its cut was
    planned but Fusion could not make it (a failed box reaching it), its cut
    was made but Bambu still sees it closed, or the planner did not see it
    (nothing planned reaches it). Changes the findings' kind and cause in place.

    findings: {layer: [finding]} in the planning frame; failures:
    [(group, kind, first layer, last layer)] of the boxes Fusion could not cut."""
    failed = {(g, k): (a, b) for g, k, a, b in failures}
    for li, items in findings.items():
        holes = [f for f in items if f['kind'] == 'hole']
        if not holes:
            continue
        z = plan.stack.mids[li]
        here = []
        for bx in plan.boxes:
            if bx.first <= li <= bx.last:
                o = bx.origin_at(z)
                a = geom.add(o, geom.mul(bx.dir, bx.start_at(z)))
                b = geom.add(o, geom.mul(bx.dir, bx.tip_at(z)))
                if geom.dist(a, b) > 0.0:
                    here.append((bx, geom.rect_corners(a, b, bx.width)))
        lp = plan.connect.get(li)
        unjoined = lp.unjoined if lp is not None else []
        for f in holes:
            poly = f['shape'][0] if f['shape'] else None
            if poly is None:
                continue
            reach = [bx for bx, rect in here if _overlaps(poly, [rect])]
            bad = [bx for bx in reach if (bx.group, bx.kind) in failed
                   and failed[(bx.group, bx.kind)][0] <= li <= failed[(bx.group, bx.kind)][1]]
            joining = [bx for bx in reach if bx.kind in ('connect', 'bridge')]
            if bad:
                names = ', '.join(f'{CUT_NAMES.get(bx.kind, bx.kind)} #{bx.group}' for bx in bad)
                f['kind'] = HOLE_CUT_FAILED
                f['cause'] = (f'A cut to this feature was planned on this layer ({names}), but Fusion could not '
                              'make it (the boolean failed), so the feature stays closed and Bambu fills it.')
            elif any(geom.point_in_polygon(f['at'], u) for u in unjoined) or _overlaps(poly, unjoined, 0.0):
                f['kind'] = HOLE_NO_CUT
                f['cause'] = ('No cut could be planned to this feature on this layer: every possible cut (to the '
                              'outside, another hole, or a lattice / spoke cut) was blocked: it would leave '
                              'material thinner than a line width beside it, cross the part\'s surface, meet a '
                              'surface too obliquely, or split the wall. Bambu fills the feature.')
            elif joining:
                names = ', '.join(f'{CUT_NAMES.get(bx.kind, bx.kind)} #{bx.group}' for bx in joining)
                narrow = [bx for bx in joining if bx.width <= 2.0 * settings.slice_closing_radius]
                why = (f' Its width ({narrow[0].width:g} mm) is not more than twice Bambu\'s slice gap closing '
                       f'radius ({settings.slice_closing_radius:g} mm), so Bambu closes it.' if narrow else
                       ' It may stop short of the outline or of the cut it should open into, or the exported mesh '
                       'closed it: look at the cut in the picture.')
                f['kind'] = HOLE_CUT_CLOSED
                f['cause'] = (f'A cut reaches this feature on this layer ({names}) and Fusion made it, but Bambu '
                              f'still sees the feature closed.{why}')
            else:
                f['kind'] = HOLE_UNPLANNED
                f['cause'] = ('No cut was planned to this feature on this layer: in the planner\'s slice of the '
                              'original part (Fusion\'s section at the middle of the layer) it is already joined '
                              'or is not there as a separate feature. The exported mesh slices differently from '
                              'Fusion\'s section here (e.g. a face right at this height, or a gap Fusion\'s '
                              'section closed). Bambu fills it.')


def build(plan, settings, findings, boolean_failures, meta, to_world=None, overhangs=None):
    """Return (status, text, summary dict).

    findings:         {layer: [bambu_check findings, each with 'z']}: what Bambu
                      would leave out of the generated part, layer by layer
                      (failed cuts included, kind 'boolean')
    boolean_failures: [(group, kind, first_layer, last_layer)]
    meta:             dict with 'component', 'source', 'direction', 'timestamp',
                      optional 'note', 'timings', 'repaired', 'mesh'
    to_world:         (x, y, z) local mm -> world mm, for positions
    overhangs:        vasepath.OverhangTracker items of the result (walls
                      printed over nothing), or None when not looked for
    """
    stack = plan.stack
    spiral = list(stack.spiral_layers)
    findings = findings or {}
    issues = expand_to_layers(plan, {li: lp.issues for li, lp in plan.connect.items()})
    initial = expand_to_layers(plan, {li: lp.summary for li, lp in plan.connect.items()})

    problems, warnings = [], []
    for li in spiral:
        items = findings.get(li, ())
        hard = tuple(sorted({f['kind'] for f in items if not f['minor']}))
        soft = tuple(sorted({f['kind'] for f in items if f['minor']}))
        if hard:
            problems.append((li, hard))
        elif soft:
            warnings.append((li, soft))
    status = STATUS_PASS if spiral and not problems else STATUS_REVIEW

    lines = []
    w = lines.append
    w('Vase contour report')
    w('===================')
    w(f'Status: {status}')
    w(f'Generated: {meta.get("timestamp", "")}')
    w(f'Component: {meta.get("component", "")}')
    w(f'Source body: {meta.get("source", "")}')
    w(f'Print direction (world): {meta.get("direction", "")}')
    if meta.get('note'):
        w(f'Note: {meta["note"]}')
    if meta.get('timings'):
        w('')
        w('Timing (creating the component not included)')
        for stage, seconds in meta['timings']:
            w(f'  {stage}: {format_seconds(seconds)}')
    w('')
    w('Settings')
    for k, v in settings.snapshot().items():
        w(f'  {k}: {v}')
    w('')
    w('Layers')
    w(f'  Part height: {stack.top_z:.3f} mm, {len(stack)} layers')
    w(f'  Solid bottom layers (not cut, not checked): {stack.first_spiral}')
    if spiral:
        w(f'  Checked spiral layers: {_zrange(stack, spiral[0], spiral[-1])}')
    else:
        w('  No spiral layers: the part is not taller than its solid bottom layers.')
    w(f'  Layers planned: {len(plan.planned)} (each on its own, at its middle)')
    if meta.get('repaired'):
        w('  Slices of the part Fusion returned with an outline that did not close, repaired before planning:')
        for li, how in meta['repaired'][:20]:
            w(f'    layer {li + 1}: {how}')
        if len(meta['repaired']) > 20:
            w(f'    ... and {len(meta["repaired"]) - 20} more')
    w('')
    w('Section before cuts (by height range)')
    init_items = []
    for li in spiral:
        s = initial.get(li)
        init_items.append((li, (s['loops'], s['islands'], s['holes']) if s else None))
    for a, b, key in _intervals(init_items):
        if key is not None:
            w(f'  {_zrange(stack, a, b)}: {key[0]} loop(s), {key[1]} island(s), {key[2]} hole(s)')
    w('')

    # cuts
    connect_ids, connect_ext, struct_ids, struct_ext, support_ids = set(), set(), set(), set(), set()
    for li in plan.planned:
        for c in plan.connect[li].cuts:
            if c.kind == 'support':
                support_ids.add(c.id)
                continue
            connect_ids.add(c.id)
            if c.exterior:
                connect_ext.add(c.id)
        for c in plan.struct.get(li, []):
            if c.line == -1:   # strip filler below a lattice crossing, not a wall
                continue
            struct_ids.add(c.id)
            if c.exterior:
                struct_ext.add(c.id)
    omitted = {}
    for li, line_id, reason in plan.struct_omitted:
        omitted[reason] = omitted.get(reason, 0) + 1
    bridge_ids = {c.id for cuts in plan.bridges.values() for c in cuts}
    w('Cuts')
    if settings.structural_enabled:
        name = 'diagonal lattice (±45°)' if settings.pattern == 'grid' else 'radial spokes'
        w(f'  Supporting pattern: {name}, {len(plan.lines)} pattern line(s)')
        if getattr(plan, 'turn', None) is not None:
            ways = 'each way (spoke lattice)' if settings.spoke_twist == TWIST_BOTH else 'in one direction'
            w(f'  Spokes twist about the axis {ways} by {math.degrees(plan.turn.total):.1f}° in total '
              f'(outermost point moves at the {settings.overhang_deg:g}° overhang limit)')
        w(f'  Pattern cuts: {len(struct_ids)} (exterior openings: {len(struct_ext)})')
        w(f'  Pattern cuts extended into holes as connectors: {len(bridge_ids)}')
        if omitted:
            w('  Pattern segments omitted (segment x planned layer):')
            for reason, n in sorted(omitted.items()):
                w(f'    {REASON_TEXT.get(reason, reason)}: {n}')
    w(f'  Connecting cuts: {len(connect_ids)} (exterior openings: {len(connect_ext)}); a cut is only on the '
      f'layers that need it')
    ribs = getattr(plan, 'support_notes', None) or []
    if support_ids or ribs:
        w(f'  Support ribs under picked overhangs: {len(support_ids)}')
    w(f'  Cut tool boxes: {len(plan.boxes)}')
    w(f'  Boolean failures: {len(boolean_failures)}')
    for group, kind, a, b in boolean_failures[:20]:
        w(f'    {kind} cut {group}: {_zrange(stack, a, b)}')
    w('')

    first_finding = {}
    w('Errors: what Bambu Studio would leave out (vase mode, sliced at the middle of each layer)')
    if meta.get('mesh'):
        w(f'  Checked on: {meta["mesh"]}')
    if not problems:
        w('  None: on every checked layer Bambu prints the whole part as one wall.')
    for a, b, kinds in _intervals(problems):
        w(f'  {_zrange(stack, a, b)}: ' + '; '.join(REASON_TEXT.get(k, k) for k in kinds))
        more, first_finding[f'{a}-{b}'] = _finding_lines(findings, a, b, to_world, False)
        lines.extend(more)
    w('')
    w('Warnings (harmless: slivers thinner than the wall, closed slots)')
    if not warnings:
        w('  None.')
    for a, b, kinds in _intervals(warnings):
        w(f'  {_zrange(stack, a, b)}: ' + '; '.join(REASON_TEXT.get(k, k) for k in kinds))
        more, first_finding[f'{a}-{b}'] = _finding_lines(findings, a, b, to_world, True)
        lines.extend(more)
    w('')
    w('Planner notes (what planning could not do; the errors above show the effect)')
    notes = [(li, tuple(sorted(issues.get(li) or ()))) for li in spiral if issues.get(li)]
    if not notes:
        w('  None.')
    for a, b, codes in _intervals(notes):
        w(f'  {_zrange(stack, a, b)}: ' + '; '.join(REASON_TEXT.get(c, c) for c in codes))
    w('')
    if ribs:
        w(f'Support ribs (overhangs picked in the report; a rib every {OVERHANG_BRIDGE:g} mm at most, ending one')
        w("layer below the overhang, so its wall holds the overhang's wall)")
        from .supports import WHY, PLACED
        for li, stretches, points, held, left, *rest in ribs:
            outcomes = rest[0] if rest else {}
            if not stretches:
                w(f'  layer {li + 1}: ' + WHY.get(next(iter(outcomes), 'no_stretch'), ''))
            elif not points:
                w(f'  layer {li + 1}: nothing over {OVERHANG_BRIDGE:g} mm over nothing, no rib needed')
            else:
                w(f'  layer {li + 1}: {held} of {points} rib(s) placed; longest stretch left over nothing '
                  f'{left:.1f} mm' + ('' if left <= OVERHANG_BRIDGE else ' (could not be held everywhere)'))
                for code, n in sorted(outcomes.items(), key=lambda kv: -kv[1]):
                    if code != PLACED:
                        w(f'    {n} rib point(s) not held: {WHY.get(code, code)}')
        if meta.get('support_log'):
            w(f'  Every rib point, with why it was or was not held: {meta["support_log"]}')
        w('')
    oh_ranges = overhang_ranges(overhangs) if overhangs is not None else []
    if overhangs is not None:
        w('Overhangs (wall printed over nothing below, found on the same slices as the errors; vase mode')
        w('prints only the wall, so a wall is held up only by the wall of the layer below; limit '
          f'{settings.overhang_deg:g}° from the print direction)')
        if not oh_ranges:
            w('  None.')
        listed = 0
        for title, part in ((f'Longer than {OVERHANG_BRIDGE:g} mm:', [r for r in oh_ranges if is_long(r)]),
                            (f'Up to {OVERHANG_BRIDGE:g} mm (short; these usually bridge fine):',
                             [r for r in oh_ranges if not is_long(r)])):
            if not part:
                continue
            w(f'  {title}')
            shown = part[:max(0, OVERHANG_LINES - listed)]
            listed += len(shown)
            for a, b, kind, longest, pt, *_ in shown:
                z = stack.mids[a]
                pos = to_world(pt[0], pt[1], z) if to_world is not None else (pt[0], pt[1], z)
                where = 'world' if to_world is not None else 'local'
                w(f'    {_zrange(stack, a, b)}: {kind}, up to {longest:.1f} mm unsupported, '
                  f'at ({pos[0]:.1f}, {pos[1]:.1f}, {pos[2]:.1f}) mm {where}')
            if len(part) > len(shown):
                w(f'    ... and {len(part) - len(shown)} more.')
        w('')
    w('This is a check of the exported mesh sliced the way Bambu Studio does; still look at the')
    w('preview in Bambu Studio (Spiral Vase on, the same layer heights) before printing.')

    summary = {
        # by layer (first, last, [kinds]); REASON_TEXT has the wording
        'problem_list': [(a, b, list(k)) for a, b, k in _intervals(problems)],
        'warning_list': [(a, b, list(k)) for a, b, k in _intervals(warnings)],
        'problem_ranges': [(stack.bands[a][0], stack.bands[b][1], list(k)) for a, b, k in _intervals(problems)],
        'first_finding': first_finding,      # {'first-last': text} the first finding of each range
        'status': status,
        'connecting_slits': len(connect_ids),
        'bridges': len(bridge_ids),
        'exterior_openings': len(connect_ext) + len(struct_ext),
        'structural_cuts': len(struct_ids),
        'boolean_failures': len(boolean_failures),
        'warning_ranges': len(_intervals(warnings)),
        'overhang_ranges': len(oh_ranges),
        # longer than OVERHANG_BRIDGE: all, and those on holes or connecting cuts
        'long_overhangs': sum(1 for r in oh_ranges if is_long(r)),
        'internal_overhangs': sum(1 for r in oh_ranges if is_long(r) and r[2] in INTERNAL_KINDS),
        'support_cuts': len(support_ids),
        'support_layers': len(ribs),
        'support_left': sum(1 for n in ribs if n[4] > OVERHANG_BRIDGE),
        # per picked layer: (layer, ribs placed, rib points, {outcome code: count}); supports.WHY has the wording
        'support_layer_list': [(n[0], n[3], n[2], dict(n[5]) if len(n) > 5 else {}) for n in ribs],
        'support_log': meta.get('support_log'),
    }
    return status, '\n'.join(lines), summary
