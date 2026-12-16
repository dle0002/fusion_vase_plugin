"""Fusion side of the add-in: frames, sections, cut booleans, output component."""
import copy
import datetime
import json
import math
import os
import re
import time
import traceback

import adsk.core
import adsk.fusion

from ...vasecore import report as vreport
from ...vasecore import pipeline
from ...vasecore.layers import LayerStack, Cancelled
from ...vasecore.section import Section, chain_polylines
from ...vasecore.tools import tool_pieces, batch_groups
from ...vasecore import vasepath
from ...vasecore import report_view
from ...vasecore import bambu_check

MM_PER_CM = 10.0
STROKE_TOL_CM = 0.001          # 0.01 mm chord tolerance when stroking section curves
PARALLEL_TOL_DEG = 0.5
ATTR_GROUP = 'VaseContour'


class SelectionError(Exception):
    pass


# ----- selections --------------------------------------------------------------

def _unit(v):
    v = v.copy()
    if not v.normalize():
        raise SelectionError('The selected direction has zero length.')
    return v


def _type_name(entity):
    return getattr(entity, 'objectType', type(entity).__name__) if entity is not None else 'nothing'


def direction_from_entity(entity):
    """Print-up vector (world) and a short description."""
    if entity is None:
        raise SelectionError('Select the print direction.')
    axis = adsk.fusion.ConstructionAxis.cast(entity)
    if axis:
        return _unit(axis.geometry.direction), f'construction axis "{axis.name}"'
    line = adsk.fusion.SketchLine.cast(entity)
    if line:
        g = line.worldGeometry
        return _unit(g.startPoint.vectorTo(g.endPoint)), 'sketch line'
    edge = adsk.fusion.BRepEdge.cast(entity)
    if edge:
        g = adsk.core.Line3D.cast(edge.geometry)
        if not g:
            raise SelectionError('The print-direction edge must be straight.')
        return _unit(g.startPoint.vectorTo(g.endPoint)), 'linear edge'
    face = adsk.fusion.BRepFace.cast(entity)
    if face:
        if not adsk.core.Plane.cast(face.geometry):
            raise SelectionError('The print-direction face must be planar.')
        ok, normal = face.evaluator.getNormalAtPoint(face.pointOnFace)
        if not ok:
            raise SelectionError('Could not evaluate the normal of the selected face.')
        up = _unit(normal)
        up.scaleBy(-1.0)  # the selected face sits on the bed
        return up, 'planar face (bed face)'
    raise SelectionError('Select a construction axis, straight edge, sketch line or planar face for the print '
                         f'direction (got {_type_name(entity)}).')


def axis_from_entity(entity):
    """(point, direction) of a radial axis in world coordinates (cm)."""
    if entity is None:
        raise SelectionError('Radial spokes need a radial axis.')
    axis = adsk.fusion.ConstructionAxis.cast(entity)
    if axis:
        g = axis.geometry
        return g.origin, _unit(g.direction)
    line = adsk.fusion.SketchLine.cast(entity)
    if line:
        g = line.worldGeometry
        return g.startPoint, _unit(g.startPoint.vectorTo(g.endPoint))
    edge = adsk.fusion.BRepEdge.cast(entity)
    if edge and adsk.core.Line3D.cast(edge.geometry):
        g = edge.geometry
        return g.startPoint, _unit(g.startPoint.vectorTo(g.endPoint))
    face = adsk.fusion.BRepFace.cast(entity)
    if face and adsk.core.Cylinder.cast(face.geometry):
        g = adsk.core.Cylinder.cast(face.geometry)
        return g.origin, _unit(g.axis)
    raise SelectionError('Select a construction axis, straight edge, sketch line or cylindrical face as the '
                         f'radial axis (got {_type_name(entity)}).')


LATTICE_DIR_MIN_DEG = 10.0   # lattice direction must be at least this far from the print axis


def lattice_dir_from_entity(entity, up):
    """World direction the lattice walls run along, checked against the print axis.

    Accepts the same entities as the print direction (axis, straight edge,
    sketch line, planar face normal). Only its component in the slice plane
    is used, so it must not be (nearly) parallel to the print direction.
    """
    d, _ = direction_from_entity(entity)
    ang = math.degrees(d.angleTo(up))
    ang = min(ang, 180.0 - ang)
    if ang < LATTICE_DIR_MIN_DEG:
        raise SelectionError(f'The lattice direction must not be parallel to the print direction '
                             f'(it is only {ang:.1f}° off; at least {LATTICE_DIR_MIN_DEG:g}° needed).')
    return d


def check_parallel(axis_dir, up):
    ang = math.degrees(axis_dir.angleTo(up))
    ang = min(ang, 180.0 - ang)
    if ang > PARALLEL_TOL_DEG:
        raise SelectionError(f'The radial axis must be parallel to the print direction '
                             f'(it is {ang:.1f}° off; limit {PARALLEL_TOL_DEG}°).')


def describe_direction(up):
    """Short text for a world direction, e.g. '(0.00, -0.71, -0.71) ≈ -Y -Z'."""
    names = ' '.join(('+' if c > 0 else '−') + n for c, n in ((up.x, 'X'), (up.y, 'Y'), (up.z, 'Z'))
                     if abs(c) > 0.2)
    return f'({up.x:.2f}, {up.y:.2f}, {up.z:.2f}) ≈ {names}'


# ----- direction preview -------------------------------------------------------

PLATE_COLOR = (40, 120, 220, 110)    # translucent blue build plate
ARROW_COLOR = (255, 140, 0, 255)     # orange "up" arrow


def _frame_axes(up):
    """Unit (x, y, z) world vectors of the local frame, as in Frame."""
    z = _unit(up)
    ref = adsk.core.Vector3D.create(1, 0, 0) if abs(z.x) < 0.9 else adsk.core.Vector3D.create(0, 1, 0)
    proj = z.copy()
    proj.scaleBy(ref.dotProduct(z))
    x = ref.copy()
    x.subtract(proj)
    x.normalize()
    return x, z.crossProduct(x), z


def _local_extents(body, x, y, z):
    """((xmin, xmax), (ymin, ymax), (zmin, zmax)) of the body along x, y, z (cm).

    Uses Fusion's oriented bounding box (tight for curved faces); falls back
    to the corners of the world bounding box (loose when tilted)."""
    def axis_dot(p, v):
        return p.x * v.x + p.y * v.y + p.z * v.z
    try:
        obb = adsk.core.Application.get().measureManager.getOrientedBoundingBox(body, x, y)
        c = obb.centerPoint
        half = (obb.length * 0.5, obb.width * 0.5, obb.height * 0.5)
        return tuple((axis_dot(c, v) - h, axis_dot(c, v) + h) for v, h in zip((x, y, z), half))
    except Exception:
        bb = body.boundingBox
        lo, hi = bb.minPoint, bb.maxPoint
        corners = [adsk.core.Point3D.create(px, py, pz) for px in (lo.x, hi.x) for py in (lo.y, hi.y)
                   for pz in (lo.z, hi.z)]
        return tuple((min(axis_dot(p, v) for p in corners), max(axis_dot(p, v) for p in corners)) for v in (x, y, z))


def _world(x, y, z, a, b, c):
    """Point a*x + b*y + c*z (cm)."""
    return adsk.core.Point3D.create(a * x.x + b * y.x + c * z.x, a * x.y + b * y.y + c * z.y,
                                    a * x.z + b * y.z + c * z.z)


def _color(rgba):
    return adsk.fusion.CustomGraphicsSolidColorEffect.create(adsk.core.Color.create(*rgba))


def draw_direction_preview(design, body, up):
    """Custom graphics showing the print direction for `body`: a translucent
    build plate under the body (perpendicular to `up`) and an arrow beside it
    pointing up. Returns the graphics group (delete it with deleteMe())."""
    x, y, z = _frame_axes(up)
    (x0, x1), (y0, y1), (z0, z1) = _local_extents(body, x, y, z)
    height = max(z1 - z0, 1e-3)
    span = max(x1 - x0, y1 - y0, height)
    margin = 0.1 * span
    thick = 0.01 * span
    tb = adsk.fusion.TemporaryBRepManager.get()
    group = design.rootComponent.customGraphicsGroups.add()

    plate = tb.createBox(adsk.core.OrientedBoundingBox3D.create(
        _world(x, y, z, (x0 + x1) * 0.5, (y0 + y1) * 0.5, z0 - thick * 0.5), x, y,
        x1 - x0 + 2 * margin, y1 - y0 + 2 * margin, thick))
    g = group.addBRepBody(plate)
    g.color = _color(PLATE_COLOR)
    g.isSelectable = False

    # Arrow at the plate's +x edge, from the plate up to just above the part top.
    ax, ay = x1 + margin, (y0 + y1) * 0.5
    r = 0.015 * span
    length = height + margin
    head = min(0.25 * length, 8 * r)
    for p1, r1, p2, r2 in ((z0, r, z0 + length - head, r), (z0 + length - head, 3 * r, z0 + length, 0.05 * r)):
        part = tb.createCylinderOrCone(_world(x, y, z, ax, ay, p1), r1, _world(x, y, z, ax, ay, p2), r2)
        g = group.addBRepBody(part)
        g.color = _color(ARROW_COLOR)
        g.isSelectable = False
    return group


# ----- local frame -------------------------------------------------------------

class Frame:
    """World -> local transform: print direction becomes +Z, part bottom z = 0."""

    def __init__(self, up):
        z = _unit(up)
        ref = adsk.core.Vector3D.create(1, 0, 0) if abs(z.x) < 0.9 else adsk.core.Vector3D.create(0, 1, 0)
        proj = z.copy()
        proj.scaleBy(ref.dotProduct(z))
        x = ref.copy()
        x.subtract(proj)
        x.normalize()
        y = z.crossProduct(x)
        o = adsk.core.Point3D.create(0, 0, 0)
        self.rot = adsk.core.Matrix3D.create()
        self.rot.setToAlignCoordinateSystems(o, x, y, z, o,
                                             adsk.core.Vector3D.create(1, 0, 0),
                                             adsk.core.Vector3D.create(0, 1, 0),
                                             adsk.core.Vector3D.create(0, 0, 1))
        self.shift = adsk.core.Matrix3D.create()

    def set_shift(self, dx, dy, dz):
        self.shift = adsk.core.Matrix3D.create()
        self.shift.translation = adsk.core.Vector3D.create(dx, dy, dz)

    def to_local_dir2d(self, v):
        """World vector -> unit (x, y) in the slice plane (translation does not apply)."""
        q = v.copy()
        q.transformBy(self.rot)
        n = math.hypot(q.x, q.y)
        return (q.x / n, q.y / n)

    def to_world_mm(self, x, y, z):
        """Local (x, y, z) in mm -> world (x, y, z) in mm."""
        inv_shift = self.shift.copy()
        inv_shift.invert()
        inv_rot = self.rot.copy()
        inv_rot.invert()
        p = adsk.core.Point3D.create(x / MM_PER_CM, y / MM_PER_CM, z / MM_PER_CM)
        p.transformBy(inv_shift)
        p.transformBy(inv_rot)
        return p.x * MM_PER_CM, p.y * MM_PER_CM, p.z * MM_PER_CM

    def to_local_point(self, p):
        q = p.copy()
        q.transformBy(self.rot)
        q.transformBy(self.shift)
        return q

    def to_world(self, tb, body):
        inv_shift = self.shift.copy()
        inv_shift.invert()
        inv_rot = self.rot.copy()
        inv_rot.invert()
        tb.transform(body, inv_shift)
        tb.transform(body, inv_rot)


def _intersect(tb, body, z_cm):
    plane = adsk.core.Plane.create(adsk.core.Point3D.create(0, 0, z_cm), adsk.core.Vector3D.create(0, 0, 1))
    try:
        return tb.planeIntersection(body, plane)
    except Exception:
        return None


def _section_polylines(tb, body, z_cm):
    wire = _intersect(tb, body, z_cm)
    polylines = []
    if wire is None:
        return polylines
    for edge in wire.edges:
        ev = edge.evaluator
        ok, t0, t1 = ev.getParameterExtents()
        if not ok:
            continue
        ok, pts = ev.getStrokes(t0, t1, STROKE_TOL_CM)
        if not ok or not pts:
            continue
        polylines.append([(p.x * MM_PER_CM, p.y * MM_PER_CM) for p in pts])
    return polylines


PLANE_NUDGE_MM = 1e-4  # keeps slice planes off horizontal faces modelled at layer mid-heights
GAP_CLOSE_MM = 0.2     # a broken slice: its open outline pieces are joined across gaps up to this
RESLICE_MM = (0.01, -0.01, 0.03, -0.03, 0.06, -0.06, 0.1, -0.1)   # then tried in turn, within the layer


def section_at(tb, body, z_mm):
    """The section of `body` at height z_mm. Fusion's plane intersection
    sometimes returns an outline that does not close (seen on a wing at two
    layers, over a band of heights, where every other layer was fine): the
    outline is then dropped and its holes look like separate islands, so no
    slits would be planned there. Such a slice is repaired: its open pieces
    are joined across gaps up to GAP_CLOSE_MM; failing that, it is taken
    again a little higher or lower (RESLICE_MM). A repaired section has
    `repaired` set to what was done (else None)."""
    polys = _section_polylines(tb, body, (z_mm + PLANE_NUDGE_MM) / MM_PER_CM)
    loops, open_count = chain_polylines(polys)
    if open_count:
        mended, left = chain_polylines(polys, close_gaps=GAP_CLOSE_MM)
        if not left and mended:
            return _repaired(mended, 'gap in an outline closed')
        for dz in RESLICE_MM:
            again = _section_polylines(tb, body, (z_mm + PLANE_NUDGE_MM + dz) / MM_PER_CM)
            got, got_open = chain_polylines(again, close_gaps=GAP_CLOSE_MM)
            if not got_open and got:
                return _repaired(got, f'sliced {dz:+.2f} mm off the layer middle')
    sec = Section(loops, open_chains=open_count)
    sec.repaired = None
    return sec


def _repaired(loops, how):
    sec = Section(loops)
    sec.repaired = how
    return sec


def _has_section(tb, body, z_cm):
    wire = _intersect(tb, body, z_cm)
    return wire is not None and wire.edges.count > 0


def prepare_local_body(body, up):
    """Temporary copy of the body in the local frame and its height in mm."""
    tb = adsk.fusion.TemporaryBRepManager.get()
    temp = tb.copy(body)
    frame = Frame(up)
    tb.transform(temp, frame.rot)
    bb = temp.boundingBox
    zmin, zmax = bb.minPoint.z, bb.maxPoint.z
    eps = 1e-5
    # Bounding boxes may be loose for curved faces: find the real extent.
    if not _has_section(tb, temp, zmin + eps):
        lo, hi = zmin, zmax
        for _ in range(30):
            mid = (lo + hi) * 0.5
            if _has_section(tb, temp, mid):
                hi = mid
            else:
                lo = mid
        zmin = lo
    if not _has_section(tb, temp, zmax - eps):
        lo, hi = zmin, zmax
        for _ in range(30):
            mid = (lo + hi) * 0.5
            if _has_section(tb, temp, mid):
                lo = mid
            else:
                hi = mid
        zmax = hi
    cx = (bb.minPoint.x + bb.maxPoint.x) * 0.5
    cy = (bb.minPoint.y + bb.maxPoint.y) * 0.5
    frame.set_shift(-cx, -cy, -zmin)
    tb.transform(temp, frame.shift)
    height_mm = (zmax - zmin) * MM_PER_CM
    events = []
    for f in temp.faces:
        fb = f.boundingBox
        for z in (fb.minPoint.z * MM_PER_CM, fb.maxPoint.z * MM_PER_CM):
            if 0.0 < z < height_mm:
                events.append(z)
    return tb, temp, frame, height_mm, sorted(set(round(z, 4) for z in events))


class FusionSource:
    def __init__(self, tb, body, stack, event_z):
        self.tb = tb
        self.body = body
        self.stack = stack
        self.event_z = event_z
        self.cache = {}
        self.section_seconds = 0.0   # time spent slicing the body (for the timing report)

    def section(self, i):
        sec = self.cache.get(i)
        if sec is None:
            t = time.perf_counter()
            sec = section_at(self.tb, self.body, self.stack.mids[i])
            self.section_seconds += time.perf_counter() - t
            self.cache[i] = sec
        return sec


# ----- booleans ----------------------------------------------------------------

def _boolean(tb, target, tool, kind):
    """booleanOperation that reports failure as False. Fusion sometimes raises
    instead of returning False (e.g. 'ASM_INCONS_REL' for nearly coincident
    faces); the modelling kernel rolls a failed operation back, so the target
    is unchanged either way."""
    try:
        return bool(tb.booleanOperation(target, tool, kind))
    except RuntimeError:
        return False


# Retries for a box whose boolean fails: grow it by these amounts (mm) in
# height at both ends and in width. Far below the 0.01 mm geometry tolerance,
# but enough to move its faces off faces that nearly coincide with them.
JITTER = ((0.0, 0.0), (0.004, 0.002), (0.011, 0.005))


def _make_box(tb, bx, jitter=(0.0, 0.0)):
    """Temporary solid for one cut box: the intersection of its tool pieces
    (a plain box, or a slanted block for lattice walls / moving ends)."""
    if jitter != (0.0, 0.0):
        bx = copy.copy(bx)
        bx.z0 -= jitter[0]
        bx.z1 += jitter[0]
        bx.width += jitter[1]
    tool = None
    inter = adsk.fusion.BooleanTypes.IntersectionBooleanType
    try:
        for c, l, w, L, W, H in tool_pieces(bx):
            obb = adsk.core.OrientedBoundingBox3D.create(
                adsk.core.Point3D.create(c[0] / MM_PER_CM, c[1] / MM_PER_CM, c[2] / MM_PER_CM),
                adsk.core.Vector3D.create(*l), adsk.core.Vector3D.create(*w),
                L / MM_PER_CM, W / MM_PER_CM, H / MM_PER_CM)
            piece = tb.createBox(obb)
            if piece is None:
                return None
            if tool is None:
                tool = piece
            elif not _boolean(tb, tool, piece, inter):
                return None
    except RuntimeError:
        return None
    return tool


BATCH_SIZE = 30   # cut tools joined into one subtraction (tools of a batch do not touch)


def _group_tool(tb, bxs):
    """One temporary solid for all boxes of a cut, or None if a boolean fails."""
    union = adsk.fusion.BooleanTypes.UnionBooleanType
    tool = None
    for bx in bxs:
        b = _make_box(tb, bx)
        if b is None:
            return None
        if tool is None:
            tool = b
        elif not _boolean(tb, tool, b, union):
            return None
    return tool


def _subtract_boxwise(tb, result, key, bxs, failures):
    """Fallback: subtract a cut box by box, retrying each box slightly
    enlarged, and record what still fails."""
    diff = adsk.fusion.BooleanTypes.DifferenceBooleanType
    for bx in bxs:
        for jitter in JITTER:
            b = _make_box(tb, bx, jitter)
            if b is not None and _boolean(tb, result, b, diff):
                break
        else:
            failures.append((key[0], key[1], bx.first, bx.last))


def apply_boxes(tb, local_body, boxes, progress, stats=None):
    """Subtract all cut boxes from a copy of the body.

    Each cut's boxes are joined into one tool. Tools that do not touch are
    joined in batches (vasecore.tools.batch_groups) and subtracted in one
    boolean, which saves most of the time: every subtraction works on the
    whole, ever more complex body. If a batch fails, its cuts are subtracted
    one by one (and, failing that, box by box) as before.

    stats: optional dict, filled with seconds spent ('build', 'join',
    'subtract') and counts ('subtractions', 'batches', 'batch_fallbacks').
    Returns (result body, [(group, kind, first layer, last layer)] failures).
    """
    result = tb.copy(local_body)
    groups = {}
    for bx in boxes:
        groups.setdefault((bx.group, bx.kind), []).append(bx)
    failures = []
    diff = adsk.fusion.BooleanTypes.DifferenceBooleanType
    union = adsk.fusion.BooleanTypes.UnionBooleanType
    st = {'build': 0.0, 'join': 0.0, 'subtract': 0.0, 'subtractions': 0, 'batches': 0, 'batch_fallbacks': 0}
    batches = batch_groups(groups, BATCH_SIZE)
    st['batches'] = len(batches)
    total = max(1, len(groups))
    done = 0
    for batch in batches:
        progress(done / total)
        t = time.perf_counter()
        tools = [(key, _group_tool(tb, groups[key])) for key in batch]
        st['build'] += time.perf_counter() - t

        good = [(key, tool) for key, tool in tools if tool is not None]
        t = time.perf_counter()
        joined = None
        if len(good) > 1:
            # join into a copy: the single tools stay intact for the fallback
            joined = tb.copy(good[0][1])
            for _, tool in good[1:]:
                if not _boolean(tb, joined, tool, union):
                    joined = None
                    break
        st['join'] += time.perf_counter() - t

        t = time.perf_counter()
        if joined is not None:
            st['subtractions'] += 1
            if _boolean(tb, result, joined, diff):
                good = []
            else:
                st['batch_fallbacks'] += 1
        elif len(good) > 1:
            st['batch_fallbacks'] += 1
        for key, tool in good:
            st['subtractions'] += 1
            if not _boolean(tb, result, tool, diff):
                _subtract_boxwise(tb, result, key, groups[key], failures)
        for key, tool in tools:
            if tool is None:
                _subtract_boxwise(tb, result, key, groups[key], failures)
        st['subtract'] += time.perf_counter() - t
        done += len(batch)
    if stats is not None:
        stats.update(st)
    return result, failures


def failure_findings(failures, boxes, stack):
    """Findings for cuts Fusion could not make: {layer: [finding]} at the box."""
    names = {'connect': 'connecting slit', 'taper': 'tapered slit ending', 'lead': 'slit lead-in',
             'support': 'support rib', 'struct': 'lattice / spoke cut', 'bridge': 'pattern connector'}
    out = {}
    for group, kind, a, b in failures:
        for bx in boxes:
            if bx.group != group or bx.kind != kind:
                continue
            for li in range(max(a, bx.first), min(b, bx.last) + 1):
                z = stack.mids[li]
                c = bx.center_at(z)
                end = geom_add(bx.origin_at(z), bx.dir, bx.tip_at(z))
                start = geom_add(bx.origin_at(z), bx.dir, bx.start_at(z))
                out.setdefault(li, []).append({
                    'kind': 'boolean', 'at': c, 'z': z, 'size': max(1.0, bx.tip_at(z) - bx.start_at(z)),
                    'minor': kind in ('struct', 'support'), 'shape': [[start, end]],
                    'title': f'Fusion could not cut this {names.get(kind, kind)} (cut #{group})',
                    'cause': ('The cut is missing on these layers. A gap in a lattice wall is harmless; a missing '
                              'connecting slit leaves its hole unconnected (reported here too).')})
    return out


def geom_add(o, d, s):
    return (o[0] + d[0] * s, o[1] + d[1] * s)


# ----- output ------------------------------------------------------------------

def _unique_name(design, base):
    names = {c.name for c in design.allComponents}
    n = 1
    while f'{base} v{n}' in names:
        n += 1
    return f'{base} v{n}'


def _report_path(comp_name):
    folder = os.path.join(os.path.expanduser('~'), 'Documents', 'VaseContourReports')
    os.makedirs(folder, exist_ok=True)
    safe = re.sub(r'[^A-Za-z0-9_.-]+', '_', comp_name).strip('_') or 'vase'
    stamp = datetime.datetime.now().strftime('%Y%m%d_%H%M%S')
    return os.path.join(folder, f'{safe}_{stamp}.txt')


# Where the result goes
TARGET_NEW_FILE = 'new_file'     # a new design file, saved in the folder of the source file
TARGET_THIS_FILE = 'this_file'   # a new component in the source design


def _file_name(doc):
    """The document's name without Fusion's version suffix (' v3')."""
    try:
        if doc.dataFile is not None:
            return doc.dataFile.name
    except Exception:
        pass
    return re.sub(r'\s+v\d+$', '', doc.name)


def _folder_of(doc):
    """The cloud folder the document is saved in, or None while it has never been saved."""
    try:
        return doc.dataFile.parentFolder if doc.dataFile is not None else None
    except Exception:
        return None


def _unique_file_name(folder, base):
    names = set()
    if folder is not None:
        try:
            names = {f.name for f in folder.dataFiles}
        except Exception:
            pass
    name, n = base, 2
    while name in names:
        name, n = f'{base} ({n})', n + 1
    return name


def new_design_file(source_design, base_name):
    """A new design document for the result (it becomes the active one).
    Returns (design, file name, folder to save it in or None)."""
    folder = _folder_of(source_design.parentDocument)
    name = _unique_file_name(folder, base_name)
    doc = adsk.core.Application.get().documents.add(adsk.core.DocumentTypes.FusionDesignDocumentType)
    design = adsk.fusion.Design.cast(doc.products.itemByProductType('DesignProductType'))
    try:
        design.fusionUnitsManager.distanceDisplayUnits = source_design.fusionUnitsManager.distanceDisplayUnits
    except Exception:
        pass
    return design, name, folder


def save_new_file(design, name, folder, source_name):
    """Save the result's document in `folder`. Returns None when saved, else why not."""
    if folder is None:
        return 'the source design has never been saved, so there is no folder to save it in'
    try:
        if design.parentDocument.saveAs(name, folder, f'Vase Contour result of {source_name}', ''):
            return None
        return 'Fusion did not save it'
    except Exception as e:
        return f'Fusion could not save it: {e}'


def add_result_component(design, result_body, source_body, settings, name=None):
    """The result body in `design`: in a new component called `name`, or in
    the root component when name is None (a design file of its own)."""
    if name is None:
        comp = design.rootComponent
    else:
        comp = design.rootComponent.occurrences.addNewComponent(adsk.core.Matrix3D.create()).component
        comp.name = name
    if design.designType == adsk.fusion.DesignTypes.ParametricDesignType:
        base = comp.features.baseFeatures.add()
        base.startEdit()
        new_body = comp.bRepBodies.add(result_body, base)
        base.finishEdit()
    else:
        new_body = comp.bRepBodies.add(result_body)
    if new_body is not None:
        new_body.name = f'{source_body.name} vase'
    comp.attributes.add(ATTR_GROUP, 'settings', settings.to_json())
    return comp


def store_result(comp, status, text, summary):
    """The check's status, summary and report, kept with the component."""
    comp.attributes.add(ATTR_GROUP, 'status', status)
    comp.attributes.add(ATTR_GROUP, 'summary', json.dumps(summary))
    comp.attributes.add(ATTR_GROUP, 'report', text[:60000])


def load_settings(design, settings_cls):
    attr = design.attributes.itemByName(ATTR_GROUP, 'settings')
    return settings_cls.from_json(attr.value) if attr else settings_cls()


def save_settings(design, settings):
    design.attributes.add(ATTR_GROUP, 'settings', settings.to_json())


# ----- driver ------------------------------------------------------------------

class Progress:
    """Maps stage progress onto a Fusion progress dialog and polls Cancel."""

    def __init__(self, ui):
        self.dlg = ui.createProgressDialog()
        self.dlg.cancelButtonText = 'Cancel'
        self.dlg.isBackgroundTranslucent = False
        self.dlg.isCancelButtonShown = True
        self.dlg.show('Vase contour', 'Starting...', 0, 1000, 0)
        self.last = 0.0

    def stage(self, name, lo, hi):
        def cb(frac):
            self.update(name, lo + (hi - lo) * max(0.0, min(1.0, frac)))
        return cb

    def update(self, name, value):
        now = time.time()
        if now - self.last > 0.1:
            self.last = now
            self.dlg.message = f'{name}  (%p%)'
            self.dlg.progressValue = int(value * 1000)
            adsk.doEvents()
        if self.dlg.wasCancelled:
            raise Cancelled()

    def close(self):
        self.dlg.hide()


def export_3mf(design, comp, path):
    """The component as a 3MF file (Fusion's mesh, medium refinement: what you
    would export for Bambu Studio)."""
    em = design.exportManager
    opts = em.createC3MFExportOptions(comp, path)
    opts.meshRefinement = adsk.fusion.MeshRefinementSettings.MeshRefinementMedium
    em.execute(opts)


def _local_mm(frame):
    """World mm -> planning frame mm, as a function of (x, y, z) (an affine map
    found by sending the origin and the three axes through the frame)."""
    def at(x, y, z):
        return frame.to_local_point(adsk.core.Point3D.create(x / MM_PER_CM, y / MM_PER_CM, z / MM_PER_CM))
    o = at(0.0, 0.0, 0.0)
    e = [at(*d) for d in ((1.0, 0.0, 0.0), (0.0, 1.0, 0.0), (0.0, 0.0, 1.0))]     # 1 mm along x, y, z
    ox, oy, oz = o.x * MM_PER_CM, o.y * MM_PER_CM, o.z * MM_PER_CM
    m = [((q.x - o.x) * MM_PER_CM, (q.y - o.y) * MM_PER_CM, (q.z - o.z) * MM_PER_CM) for q in e]
    return lambda x, y, z: (ox + m[0][0] * x + m[1][0] * y + m[2][0] * z,
                            oy + m[0][1] * x + m[1][1] * y + m[2][1] * z,
                            oz + m[0][2] * x + m[1][2] * y + m[2][2] * z)


def run(ui, design, source_body, up, direction_text, settings, axis=None, lattice_dir=None, supports=None,
        target=TARGET_NEW_FILE):
    """Plan, cut, and check the result the way Bambu Studio slices it.
    Returns (component, status, summary, report path). With TARGET_NEW_FILE
    the component is the root of a new design file, and summary['new_file']
    says where it was saved.

    lattice_dir: optional world vector the lattice walls run along.
    supports: overhangs picked in the report page to hold with support ribs
    target: TARGET_NEW_FILE or TARGET_THIS_FILE, where the result goes
    """
    prog = Progress(ui)
    timings = []          # (stage, seconds), reported when settings.report_timing
    clock = [time.perf_counter()]

    def lap(stage):
        now = time.perf_counter()
        timings.append((stage, now - clock[0]))
        clock[0] = now
    start = clock[0]
    try:
        prog.update('Preparing body', 0.0)
        tb, local, frame, height, events = prepare_local_body(source_body, up)
        if axis is not None:
            p = frame.to_local_point(axis[0])
            settings.spoke_center = (p.x * MM_PER_CM, p.y * MM_PER_CM)
        settings.lattice_dir = frame.to_local_dir2d(lattice_dir) if lattice_dir is not None else None
        stack = LayerStack(settings.first_layer_height, settings.layer_height, height, settings.bottom_layers)
        source = FusionSource(tb, local, stack, events)
        lap('Preparing body')

        plan_cb = prog.stage('Planning', 0.02, 0.6)
        plan = pipeline.plan(source, settings, lambda name, frac: plan_cb(frac) or True, supports)
        lap('Planning')
        timings.append(('  of which slicing the body in Fusion', source.section_seconds))

        prog.update('Cutting', 0.6)
        cut_stats = {}
        result, failures = apply_boxes(tb, local, plan.boxes, prog.stage('Cutting', 0.6, 0.8), cut_stats)
        lap(f'Cutting ({len(plan.boxes)} boxes)')
        timings.append(('  of which building the cut tools', cut_stats['build']))
        timings.append((f'  of which joining tools into {cut_stats["batches"]} batches', cut_stats['join']))
        fallback = (f', {cut_stats["batch_fallbacks"]} batch(es) redone cut by cut'
                    if cut_stats['batch_fallbacks'] else '')
        timings.append((f'  of which subtracting ({cut_stats["subtractions"]} subtractions{fallback})',
                        cut_stats['subtract']))

        # the result as a new file or component, exported as a 3MF and sliced like Bambu Studio
        frame.to_world(tb, result)
        prog.update('Exporting the 3MF', 0.8)
        source_name = _file_name(design.parentDocument)
        if target == TARGET_NEW_FILE:
            out_design, name, folder = new_design_file(design, f'{source_name} - {source_body.name} vase')
            comp = add_result_component(out_design, result, source_body, settings)
        else:
            out_design, name = design, _unique_name(design, f'{source_body.name} vase')
            comp = add_result_component(design, result, source_body, settings, name)
        path = _report_path(name)
        mesh_path = os.path.splitext(path)[0] + '.3mf'
        meta = {
            'timestamp': datetime.datetime.now().strftime('%Y-%m-%d %H:%M:%S'),
            'source': f'{source_body.name} in {source_name}', 'component': name,
            'direction': f'({up.x:.4f}, {up.y:.4f}, {up.z:.4f}) from {direction_text}'
                         + (' (flipped)' if settings.flip_direction else ''),
            # slices of the part Fusion returned broken and that were repaired (section_at)
            'repaired': sorted((li, sec.repaired) for li, sec in source.cache.items()
                               if getattr(sec, 'repaired', None)),
        }
        found, views = {}, {}
        # walls printed over nothing, found on the same slices: what each layer's
        # planned cuts are tells what an overhang belongs to
        tracker = vasepath.OverhangTracker(settings.slicer_wall_width) if vasepath.available() else None

        def cuts_at(li):
            lp = plan.connect.get(li)
            return ([('support' if c.kind == 'support' else 'connect', vasepath.footprint(c))
                     for c in (lp.cuts if lp is not None else ())]
                    + [('pattern', vasepath.footprint(c)) for c in plan.struct.get(li, []) + plan.bridges.get(li, [])])

        def overhangs(li, mat):
            if li < stack.first_spiral:
                tracker.solid(mat)
            else:
                tracker.layer(li, mat, settings.overhang_step(stack.dz(li)), source.section(li), cuts_at(li))
        try:
            export_3mf(out_design, comp, mesh_path)
            verts, tris = bambu_check.read_3mf(mesh_path)
            to_local = _local_mm(frame)
            verts = [to_local(*v) for v in verts]
            lap('Exporting the 3MF')
            found, views, _, z0 = bambu_check.check_mesh(
                verts, tris, stack, settings.slicer_wall_width, settings.slice_closing_radius,
                prog.stage('Slicing the 3MF like Bambu Studio', 0.82, 0.99),
                overhangs if tracker is not None else None)
            for li, items in found.items():
                for f in items:
                    f['z'] = stack.mids[li] + z0
            meta['mesh'] = (f'{mesh_path} ({len(tris)} triangles; sliced at the middle of each layer, outer '
                            f'wall {settings.slicer_wall_width:g} mm, gap closing radius '
                            f'{settings.slice_closing_radius:g} mm)')
            lap('Slicing the 3MF like Bambu Studio')
        except Cancelled:
            # the result component is made already: keep it, unchecked
            found, views = {}, {}
            meta['note'] = 'the check was cancelled, so the result was not checked (the 3MF is saved).'
        except Exception:
            meta['note'] = ('the 3MF could not be exported or read, so the result was not checked: '
                            + traceback.format_exc(limit=3))
        try:
            # why each feature Bambu fills is not joined: no cut planned, cut failed, or cut made but closed
            vreport.explain_holes(found, plan, failures, settings)
        except Exception:
            meta['note'] = ((meta['note'] + ' ') if meta.get('note') else '') + (
                'explaining why features are not joined failed: ' + traceback.format_exc(limit=3))
        for li, items in failure_findings(failures, plan.boxes, stack).items():
            found.setdefault(li, [])[:0] = items
            if li in views:
                views[li].setdefault('hilite', []).extend(p for f in items for p in f['shape'])
        if settings.report_timing:
            meta['timings'] = list(timings)
        if supports:
            # what happened at each rib point under the picked overhangs, and why
            from ...vasecore.supports import log_text
            log_path = os.path.splitext(path)[0] + '_supports.log'
            try:
                with open(log_path, 'w', encoding='utf-8') as fh:
                    fh.write(log_text(plan.support_log, stack, frame.to_world_mm))
                meta['support_log'] = log_path
            except OSError:
                pass
        items = tracker.items if tracker is not None and 'mesh' in meta else None
        status, text, summary = vreport.build(plan, settings, found, failures, meta, frame.to_world_mm, items)
        if 'mesh' not in meta:
            status = summary['status'] = vreport.STATUS_REVIEW
        summary['mesh'] = mesh_path if 'mesh' in meta else None
        ranges = vreport.overhang_ranges(items) if items is not None else []
        if summary['problem_list'] or summary['warning_list'] or ranges:
            # the report as a page with pictures, next to the text report
            view_path = os.path.splitext(path)[0] + '.html'
            errors = report_view.layer_entries(summary['problem_list'], views, stack, vreport.REASON_TEXT, found,
                                               frame.to_world_mm)
            warns = report_view.layer_entries(summary['warning_list'], views, stack, vreport.REASON_TEXT, found,
                                              frame.to_world_mm, minor=True)
            overs, _ = report_view.overhang_entries(ranges, tracker.views if tracker is not None else {}, stack,
                                                    frame.to_world_mm, vreport.OVERHANG_LINES,
                                                    vreport.OVERHANG_BRIDGE)
            try:
                report_view.write(view_path, name, errors, warns, overs, settings.slicer_wall_width,
                                  settings.overhang_deg, len(ranges), vreport.OVERHANG_BRIDGE)
                summary['report_view'] = view_path
                text += f'\nReport with pictures: {view_path}\n'
            except OSError:
                pass
        store_result(comp, status, text, summary)
        with open(path, 'w', encoding='utf-8') as fh:
            fh.write(text)
        if target == TARGET_NEW_FILE:
            # saved last, so the stored check result is in the saved file
            prog.update('Saving the new file', 0.995)
            summary['new_file'] = {'name': name, 'folder': folder.name if folder is not None else None,
                                   'not_saved': save_new_file(out_design, name, folder, source_name)}
        if settings.report_timing:
            lap('Creating the report')
            timings.append(('Total', time.perf_counter() - start))
            summary['timings'] = timings
        return comp, status, summary, path
    finally:
        prog.close()
