"""Planning pipeline, independent of Fusion.

A `source` provides:
    source.stack         LayerStack
    source.section(i)    Section of the *original* body at layer i (cached)
    source.event_z       z heights (mm) where faces start or end
"""
from .layers import Cancelled
from .planner import ConnectPlanner, IdGen
from .structural import StructPlanner, make_lines, spoke_turn
from .params import TWIST_NONE
from .tools import build_boxes


class Plan:
    def __init__(self):
        self.stack = None
        self.planned = []
        self.connect = {}        # layer -> LayerPlan
        self.struct = {}         # layer -> [Cut]
        self.struct_omitted = []
        self.lines = []
        self.bridges = {}        # layer -> [Cut] pattern cuts extended as connectors
        self.note = None
        self.boxes = []
        self.turn = None         # SpokeTurn of twisted spokes, or None
        self.support_notes = []  # SupportPlanner.notes: support ribs under picked overhangs
        self.support_log = []    # SupportPlanner.log: what happened at each rib point


def _stage(progress, name, lo, hi):
    def cb(frac):
        if progress is not None and progress(name, lo + (hi - lo) * frac) is False:
            raise Cancelled()
    return cb


def _pattern_lines(source, settings, planned):
    """(pattern lines, bbox, spoke turn) for the structural pattern, or ([], None, None)."""
    if not settings.structural_enabled:
        return [], None, None
    boxes = [s.bbox for s in (source.section(i) for i in planned) if not s.is_empty]
    if not boxes:
        return [], None, None
    bbox = (min(b[0] for b in boxes), min(b[1] for b in boxes),
            max(b[2] for b in boxes), max(b[3] for b in boxes))
    center = settings.spoke_center if settings.pattern == 'spokes' and settings.spoke_center \
        else ((bbox[0] + bbox[2]) * 0.5, (bbox[1] + bbox[3]) * 0.5)
    turn = None
    if settings.pattern == 'spokes' and settings.spoke_twist != TWIST_NONE:
        # Measured on every spiral layer: the twisted spokes are planned on
        # every layer anyway, and the turn rate depends on each layer's radius.
        turn = spoke_turn(source.stack, source.section, center, settings)
    return make_lines(settings, bbox, center, source.stack.top_z, turn), bbox, turn


def plan(source, settings, progress=None, supports=None):
    """Plan all cuts so that every layer is one continuous outline:

    1. the structural pattern (diagonal lattice or radial spokes), keeping
       the overhang limit where its cuts start and end;
    2. pattern cuts extended into holes as connectors ("bridges");
    3. on each layer, the shortest cuts that join the holes still
       unconnected: to a pattern cut, another cut, another hole or the
       outer surface, whichever is shortest. Only on the layers that need
       them; nothing is carried over from the layer below.

    Every spiral layer is planned on its own. Without a pattern, only step 3.
    supports: overhangs picked in the report to hold with support ribs
    (supports.SupportPlanner.support), or None."""
    stack = source.stack
    result = Plan()
    result.stack = stack
    if stack.first_spiral >= len(stack):
        return result

    # Every spiral layer is planned on its own, at its middle (where the slicer samples it).
    layers = list(stack.spiral_layers)
    slicing = _stage(progress, 'Slicing the part', 0.0, 0.3)
    for n, li in enumerate(layers):
        source.section(li)
        if n % 5 == 0:
            slicing(n / len(layers))
    result.planned = layers
    ids = IdGen()
    lines, bbox, result.turn = _pattern_lines(source, settings, layers)
    result.lines = lines
    cp = ConnectPlanner(settings, ids)
    if lines:
        from .connectors import BridgePlanner, root_loops
        from .planner import LayerPlan
        no_slits = {li: LayerPlan(li) for li in layers}
        sp = StructPlanner(settings, ids)
        result.struct = sp.plan(stack, layers, source.section, no_slits, lines, bbox,
                                _stage(progress, 'Planning the pattern', 0.3, 0.55))
        result.struct_omitted = sp.omitted
        bp = BridgePlanner(settings)
        result.bridges = bp.plan(stack, layers, source.section, result.struct,
                                 _stage(progress, 'Extending pattern cuts into holes', 0.55, 0.65))
        pre = {li: list(result.struct.get(li, [])) + list(result.bridges.get(li, [])) for li in layers}
        roots = {li: root_loops(pre[li]) for li in layers}
        result.connect = cp.plan(
            stack, layers, source.section, _stage(progress, 'Planning connecting cuts', 0.65, 0.95),
            pre_cuts=pre, pre_unions=bp.unions, pre_roots=roots)
        # short pattern pieces left out where they kept a hole from being connected
        for li, gone in cp.dropped.items():
            if li in result.struct:
                result.struct[li] = [c for c in result.struct[li] if c.id not in gone]
        # what the pattern and connector planners noted (issues, flat cut roofs)
        for planner_ in (bp, sp):
            for li in set(planner_.issues) | set(planner_.roofs):
                if li in result.connect:
                    result.connect[li].issues |= planner_.issues.get(li, set())
                    result.connect[li].roofs += planner_.roofs.get(li, [])
    else:
        result.connect = cp.plan(stack, layers, source.section,
                                 _stage(progress, 'Planning connecting cuts', 0.3, 0.95))

    if supports:
        from .supports import SupportPlanner
        sup = SupportPlanner(settings, ids)
        sup.support(result, source.section, supports, _stage(progress, 'Planning support cuts', 0.95, 0.99))
        result.support_notes = sup.notes
        result.support_log = sup.log

    cuts_by_layer = {li: list(result.connect[li].cuts) + list(result.struct.get(li, [])) +
                     list(result.bridges.get(li, [])) for li in layers}
    result.boxes = build_boxes(stack, layers, cuts_by_layer, settings.overhang_step)
    if progress is not None:
        progress('Planning done', 1.0)
    return result


def expand_to_layers(plan_result, values):
    """Spread a {planned layer: value} dict to every spiral layer."""
    out = {}
    planned = plan_result.planned
    for k, li in enumerate(planned):
        nxt = planned[k + 1] if k + 1 < len(planned) else len(plan_result.stack)
        for j in range(li, nxt):
            out[j] = values.get(li)
    return out
