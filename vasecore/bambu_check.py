"""Check a part the way Bambu Studio slices it in spiral vase mode.

What Bambu Studio does (from its source code, BambuStudio master, October
2026: Slicing.cpp, PrintObjectSlice.cpp, TriangleMeshSlicer.cpp,
PerimeterGenerator.cpp):

- It slices the triangle mesh (a 3MF is used as it is, without repair) once
  per layer, at the exact middle of the layer; layers start at the mesh's
  lowest point. Nothing between two layer middles is seen.
- A vertex exactly in the cutting plane counts as above it, so an edge lying
  in the plane belongs to the face below.
- The cut segments are joined into loops by the mesh's connectivity; ends
  left open are joined across gaps up to 2 mm.
- Cracks narrower than twice the gap closing radius are closed (offset out,
  then back in by slice_closing_radius).
- Spiral vase mode keeps one outline: holes are filled and only the largest
  island is kept.
- The wall is that outline moved inward by half the outer wall width
  (classic wall generator, also in vase mode); if a neck splits it, only the
  largest piece is printed.

check_layer() reports, for one layer, everything of the part Bambu would
leave out, with where and how big. Pure Python (pyclipper for the polygon
work), so it runs in Fusion and in the offline tests.
"""
import math
import xml.etree.ElementTree as ET
import zipfile

from . import geom, vasepath
from .section import Section

pyclipper = vasepath.pyclipper
SCALE = vasepath.SCALE

GAP_JOIN = 2.0          # mm: open loop ends joined across gaps up to this (Bambu: make_loops max_gap)
FINDINGS_MAX = 8        # findings kept per layer
_NECK_STEP = 0.1        # mm between the points compared when locating a neck
_NECK_POINTS = 500      # most points per side compared when locating a neck

_UNITS = {'micron': 0.001, 'millimeter': 1.0, 'centimeter': 10.0, 'inch': 25.4, 'foot': 304.8, 'meter': 1000.0}


# ----- the 3MF ---------------------------------------------------------------------

def _matrix(text):
    """3MF transform (12 numbers, row vectors) -> function (x, y, z) -> (x, y, z)."""
    if not text:
        return None
    m = [float(v) for v in text.split()]
    return lambda x, y, z: (x * m[0] + y * m[3] + z * m[6] + m[9],
                            x * m[1] + y * m[4] + z * m[7] + m[10],
                            x * m[2] + y * m[5] + z * m[8] + m[11])


def read_3mf(path):
    """(vertices [(x, y, z) mm], triangles [(i, j, k)]) of all objects placed
    on the build plate of a 3MF file, with their transforms applied."""
    with zipfile.ZipFile(path) as z:
        name = next((n for n in z.namelist() if n.lower().endswith('.model') and '3d/' in n.lower()), None)
        if name is None:
            raise ValueError('no 3D model in the 3MF file')
        root = ET.fromstring(z.read(name))
    ns = root.tag[:root.tag.index('}') + 1] if root.tag.startswith('{') else ''
    unit = _UNITS.get(root.get('unit', 'millimeter'), 1.0)
    objects = {o.get('id'): o for o in root.iter(ns + 'object')}
    verts, tris = [], []

    def add(obj, tf):
        mesh = obj.find(ns + 'mesh')
        if mesh is not None:
            base = len(verts)
            for v in mesh.find(ns + 'vertices'):
                p = (float(v.get('x')), float(v.get('y')), float(v.get('z')))
                verts.append(tf(*p) if tf else p)
            for t in mesh.find(ns + 'triangles'):
                tris.append((base + int(t.get('v1')), base + int(t.get('v2')), base + int(t.get('v3'))))
        comps = obj.find(ns + 'components')
        for c in (comps if comps is not None else ()):
            inner = _matrix(c.get('transform'))
            child = objects.get(c.get('objectid'))
            if child is None:
                continue
            if inner and tf:
                add(child, lambda x, y, z, a=inner, b=tf: b(*a(x, y, z)))
            else:
                add(child, inner or tf)

    build = root.find(ns + 'build')
    for item in (build if build is not None else ()):
        obj = objects.get(item.get('objectid'))
        if obj is not None:
            add(obj, _matrix(item.get('transform')))
    if unit != 1.0:
        verts = [(x * unit, y * unit, z * unit) for x, y, z in verts]
    return verts, tris


# ----- slicing the mesh like Bambu --------------------------------------------------

def slice_mesh(verts, tris, zs, progress=None):
    """{index: (loops [[(x, y)]], open ends joined)} for each height in zs
    (z measured like the vertices). Loops are found through the mesh's
    edges; a vertex at the height counts as above it (Bambu's rule)."""
    order = sorted(range(len(tris)), key=lambda t: min(verts[i][2] for i in tris[t]))
    zmin = [min(verts[i][2] for i in tris[t]) for t in order]
    zmax = [max(verts[i][2] for i in tris[t]) for t in order]
    out = {}
    active, nxt = [], 0
    for n, (idx, z) in enumerate(sorted(enumerate(zs), key=lambda p: p[1])):
        if progress is not None and n % 10 == 0:
            progress(n / max(1, len(zs)))
        while nxt < len(order) and zmin[nxt] <= z:
            active.append(nxt)
            nxt += 1
        active = [k for k in active if zmax[k] >= z]
        segs = []
        for k in active:
            t = tris[order[k]]
            above = [verts[i][2] >= z for i in t]
            if all(above) or not any(above):
                continue
            pts = []
            for a, b in ((0, 1), (1, 2), (2, 0)):
                if above[a] == above[b]:
                    continue
                ia, ib = t[a], t[b]
                pa, pb = verts[ia], verts[ib]
                if pa[2] == z:
                    pts.append((('v', ia), (pa[0], pa[1])))
                elif pb[2] == z:
                    pts.append((('v', ib), (pb[0], pb[1])))
                else:
                    s = (z - pa[2]) / (pb[2] - pa[2])
                    pts.append(((min(ia, ib), max(ia, ib)),
                                (pa[0] + s * (pb[0] - pa[0]), pa[1] + s * (pb[1] - pa[1]))))
            if len(pts) == 2 and pts[0][0] != pts[1][0]:
                segs.append((pts[0], pts[1]))
        out[idx] = _loops(segs)
    return out


def _loops(segs):
    """Join segments sharing an edge key into loops; join leftover open
    chains across gaps up to GAP_JOIN. (loops [[(x, y)]], ends joined)."""
    nbr = {}
    pos = {}
    for (ka, pa), (kb, pb) in segs:
        nbr.setdefault(ka, []).append(kb)
        nbr.setdefault(kb, []).append(ka)
        pos[ka], pos[kb] = pa, pb
    seen = set()
    loops, chains = [], []
    for start in nbr:
        if start in seen:
            continue
        seen.add(start)
        chain = [start]
        closed = False
        for direction in (0, 1):            # walk one way, then the other from the start
            cur = chain[-1] if direction == 0 else chain[0]
            while True:
                nxt = next((k for k in nbr[cur] if k not in seen), None)
                if nxt is None:
                    if direction == 0 and len(chain) > 2 and start in nbr[cur]:
                        closed = True
                    break
                seen.add(nxt)
                if direction == 0:
                    chain.append(nxt)
                else:
                    chain.insert(0, nxt)
                cur = nxt
            if closed:
                break
        pts = [pos[k] for k in chain]
        (loops if closed else chains).append(pts)
    joined = 0
    if chains:
        from .section import chain_polylines
        more, left = chain_polylines(chains, close_gaps=GAP_JOIN)
        joined = len(chains) - left
        loops.extend(more)
    return [l for l in loops if len(l) > 2], joined


# ----- one layer in Bambu's vase mode -----------------------------------------------

def _paths_mm(paths):
    return [[(x / SCALE, y / SCALE) for x, y in p] for p in paths]


def _piece(p):
    area = abs(pyclipper.Area(p)) / (SCALE * SCALE)
    xs, ys = [x for x, _ in p], [y for _, y in p]
    length = max(math.hypot(max(xs) - min(xs), max(ys) - min(ys)) / SCALE, 1e-9)
    pts = [(x / SCALE, y / SCALE) for x, y in p]
    c = geom.centroid(pts)
    if not geom.point_in_polygon(c, pts):
        c = pts[0]
    return area, length, area / length, c, pts + pts[:1]


def _dense(path, box=None):
    pts = [(x / SCALE, y / SCALE) for x, y in path]
    total = sum(geom.dist(pts[i], pts[(i + 1) % len(pts)]) for i in range(len(pts)))
    step = max(_NECK_STEP, total / _NECK_POINTS)
    out = []
    for i in range(len(pts)):
        a, b = pts[i], pts[(i + 1) % len(pts)]
        n = max(1, int(geom.dist(a, b) / step))
        for k in range(n):
            q = geom.lerp(a, b, k / n)
            if box is None or (box[0] <= q[0] <= box[2] and box[1] <= q[1] <= box[3]):
                out.append(q)
    return out


def _neck(sec, piece, main, width):
    """((x, y), material width there) where the material joining two wall
    pieces is narrowest, or None."""
    xs, ys = [x for x, _ in piece], [y for _, y in piece]
    m = width + 2.0
    box = (min(xs) / SCALE - m, min(ys) / SCALE - m, max(xs) / SCALE + m, max(ys) / SCALE + m)
    a, b = _dense(piece), _dense(main, box)
    if not a or not b:
        return None
    pairs = []
    for p in a:
        q = min(b, key=lambda q: (p[0] - q[0]) ** 2 + (p[1] - q[1]) ** 2)
        pairs.append((geom.dist(p, q), p, q))
    pairs.sort(key=lambda t: t[0])
    best = None
    for _, p, q in pairs[:max(20, len(pairs) // 5)]:
        c = geom.lerp(p, q, 0.5)
        if not sec.in_material(c):
            continue
        hit = sec.nearest_boundary(c, max_radius=width)
        if hit is None:
            continue
        d = geom.sub(c, hit[1])
        n = geom.length(d)
        across = 0.0
        if n > 0:
            d = geom.mul(d, 1.0 / n)
            while across < width and sec.in_material(geom.add(c, geom.mul(d, across + 0.005))):
                across += 0.005
        t = hit[0] + across
        if best is None or t < best[1]:
            best = (c, t)
    return best


def material(loops, closing_radius):
    """A layer's material as Bambu slices it (Clipper paths): the loops
    joined even-odd, gaps narrower than twice closing_radius closed."""
    if pyclipper is None or not loops:
        return []
    c = pyclipper.Pyclipper()
    c.AddPaths([vasepath._ints(l) for l in loops if len(l) > 2], pyclipper.PT_SUBJECT, True)
    mat = c.Execute(pyclipper.CT_UNION, pyclipper.PFT_EVENODD, pyclipper.PFT_EVENODD)
    if closing_radius > 0.0 and mat:
        mat = vasepath._offset(vasepath._offset(mat, closing_radius), -closing_radius)
    return [p for p in mat if abs(pyclipper.Area(p)) > (0.001 * SCALE) ** 2]


def check_layer(loops, wall_width, closing_radius, mat=None):
    """What Bambu (spiral vase) leaves out of one layer.

    loops: the layer's outlines [[(x, y)] mm] (any orientation). Returns
    (findings, view): findings [{'kind', 'at': (x, y), 'size', 'title',
    'cause', 'minor', 'shape': [polylines mm]}], most important first;
    view {'outline', 'loops', 'hilite'} polylines in mm for the report page.
    kinds: 'island' (an island other than the largest: dropped), 'hole'
    (a hole: filled, so its wall is missing), 'closed_slot' (a narrow closed
    void: a cut that reaches nothing; filled), 'neck' (the wall splits and a
    piece of the part is left out). mat: the layer's material if known
    (material())."""
    if pyclipper is None or not loops:
        return [], None
    if mat is None:
        mat = material(loops, closing_radius)
    if not mat:
        return [], None
    outers = [p for p in mat if pyclipper.Orientation(p)]
    holes = [p for p in mat if not pyclipper.Orientation(p)]
    main = max(outers, key=lambda p: abs(pyclipper.Area(p)))
    out = []
    for p in outers:
        if p is main:
            continue
        area, length, width, at, poly = _piece(p)
        thin = width < wall_width
        out.append({'kind': 'island', 'at': at, 'size': length, 'minor': thin, 'shape': [poly],
                    'title': f'Separate piece dropped: {area:.1f} mm², {length:.1f} mm across',
                    'cause': ('Vase mode prints only the largest island, so Bambu leaves this piece out. '
                              + ('It is thinner than the wall (a sliver between cuts): usually harmless.' if thin else
                                 'The cuts (or the part itself) separate it from the rest of the layer: check '
                                 'the cuts around the outlined piece.'))})
    for p in holes:
        area, length, width, at, poly = _piece(p)
        if width < wall_width:
            out.append({'kind': 'closed_slot', 'at': at, 'size': length, 'minor': True, 'shape': [poly],
                        'title': f'Closed slot filled: {length:.1f} mm long, {width:.2f} mm wide',
                        'cause': ('A cut that reaches neither a hole nor the outside on this layer (a slit or '
                                  'pattern slot stopping short, or a cut Fusion could not make). Bambu fills it; '
                                  'harmless for the outline, only this cut is missing here.')})
        else:
            out.append({'kind': 'hole', 'at': at, 'size': length, 'minor': False, 'shape': [poly],
                        'title': f'Hole filled: {area:.1f} mm², {length:.1f} mm across',
                        'cause': ('This internal feature is not joined to the outline on this layer (no cut '
                                  'reaches it), so Bambu fills it and prints only the outline: the feature\'s '
                                  'wall is missing on this layer.')})
    # the wall: the largest island moved inward by half the wall width
    o = pyclipper.PyclipperOffset(miter_limit=vasepath.MITER_LIMIT)
    o.AddPaths([main], pyclipper.JT_MITER, pyclipper.ET_CLOSEDPOLYGON)
    wall = [p for p in o.Execute(-0.5 * wall_width * SCALE) if abs(pyclipper.Area(p)) > (0.01 * SCALE) ** 2]
    wall_outer = [p for p in wall if pyclipper.Orientation(p)]
    sec = Section(_paths_mm([main]))
    if len(wall_outer) > 1:
        main_wall = max(wall_outer, key=lambda p: abs(pyclipper.Area(p)))
        for p in sorted((q for q in wall_outer if q is not main_wall), key=lambda q: -abs(pyclipper.Area(q)))[:4]:
            lost = vasepath._clip([main], vasepath._offset([p], 0.5 * wall_width), pyclipper.CT_INTERSECTION)
            area = sum(abs(pyclipper.Area(q)) for q in lost) / (SCALE * SCALE)
            found = _neck(sec, p, main_wall, wall_width)
            at = found[0] if found else _piece(p)[3]
            neck = f' about {found[1]:.2f} mm wide' if found else ''
            out.append({'kind': 'neck', 'at': at, 'size': max(3.0, _piece(p)[1]), 'minor': area < 1.0,
                        'shape': _paths_mm(lost),
                        'title': f'Wall split at a neck{neck}: {area:.1f} mm² of the part left out',
                        'cause': (f'The {wall_width:g} mm wall does not fit through the neck, so Bambu\'s wall '
                                  'splits there and only the largest piece is printed. The neck is between a '
                                  'cut and the surface, two cuts, or in the part itself.')})
    out.sort(key=lambda f: (f['minor'], -f['size']))
    view = {'outline': vasepath._mm_paths(mat), 'loops': vasepath._mm_paths(wall),
            'hilite': [s for f in out for s in f['shape']]}
    return out[:FINDINGS_MAX], view


def check_mesh(verts, tris, stack, wall_width, closing_radius, progress=None, layer_hook=None):
    """Slice the mesh like Bambu (layer middles, z from the mesh's lowest
    point) and check every spiral layer: ({layer: findings}, {layer: view},
    {layer: loops count}, lowest point z of the mesh).

    layer_hook(layer, material): called bottom-up with each layer's material
    (Clipper paths), first for the last solid bottom layer (if any), then
    for every spiral layer (e.g. to find walls printed over nothing)."""
    z0 = min(v[2] for v in verts)
    layers = list(stack.spiral_layers)
    solid = [stack.first_spiral - 1] if layer_hook is not None and stack.first_spiral > 0 else []
    sliced = slice_mesh(verts, tris, [stack.mids[li] + z0 for li in solid + layers],
                        (lambda f: progress(0.5 * f)) if progress else None)
    if solid:
        layer_hook(solid[0], material(sliced[0][0], closing_radius))
    found, views, counts = {}, {}, {}
    for n, li in enumerate(layers):
        if progress is not None and n % 10 == 0:
            progress(0.5 + 0.5 * n / max(1, len(layers)))
        loops, _ = sliced[n + len(solid)]
        counts[li] = len(loops)
        mat = material(loops, closing_radius)
        if layer_hook is not None:
            layer_hook(li, mat)
        items, view = check_layer(loops, wall_width, closing_radius, mat)
        if not loops:
            items = [{'kind': 'empty', 'at': (0.0, 0.0), 'size': 1.0, 'minor': False, 'shape': [],
                      'title': 'Nothing sliced on this layer', 'cause': 'The mesh has no outline at this height.'}]
        if items:
            found[li] = items
            if view is not None:
                views[li] = view
    return found, views, counts, z0
