"""Debug a generated vase body exported as STEP: what will the slicer see?

    python tools/inspect_step.py block_test.step [--layer 0.2] [--first 0.2]
        [--line-width 0.4] [--bottom 1] [--res 0.03] [--out debug_layers]
        [--layers 5,20,40]

Needs OpenCascade Python bindings, numpy, scipy and pillow
(pip install cadquery-ocp numpy scipy pillow). Not used by the add-in.

Per layer (sliced at mid-height, print direction +Z of the file):
  * CAD contours: closed loops of the exact section
  * wall-path: loops of the single wall a vase slicer prints (outline inset by
    half a line width, sharp corners); a continuous spiral needs 1
  * slicer contours: loops after dropping material thinner than one line
    width (morphological opening), roughly what a single-wall slicer keeps
  * thin cuts: void channels narrower than one line width, i.e. places where
    the slicer prints ONE wall instead of the two walls of a cut
  * lost skin: strips of material thinner than a line width longer than 1 mm,
    e.g. a cut running along a face; the slicer drops them and the outer wall
    there disappears
Layers where the two counts differ or are not 1 are written as PNG images:
  grey = material kept, red = material the slicer drops,
  blue = cuts narrower than a line width, white = cuts / outside.
"""
import argparse
import os
import sys

import numpy as np
from PIL import Image, ImageDraw
from scipy import ndimage

from OCP.STEPControl import STEPControl_Reader
from OCP.IFSelect import IFSelect_RetDone
from OCP.BRepAlgoAPI import BRepAlgoAPI_Section
from OCP.gp import gp_Pln, gp_Pnt, gp_Dir
from OCP.TopExp import TopExp_Explorer
from OCP.TopAbs import TopAbs_EDGE
from OCP.TopoDS import TopoDS
from OCP.BRepAdaptor import BRepAdaptor_Curve
from OCP.GCPnts import GCPnts_QuasiUniformDeflection
from OCP.Bnd import Bnd_Box
from OCP.BRepBndLib import BRepBndLib

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from vasecore.section import Section, chain_polylines   # noqa: E402
from vasecore import vasepath                             # noqa: E402


def load(path):
    r = STEPControl_Reader()
    if r.ReadFile(path) != IFSelect_RetDone:
        raise SystemExit(f'cannot read {path}')
    r.TransferRoots()
    return r.OneShape()


def bbox(shape):
    b = Bnd_Box()
    BRepBndLib.Add_s(shape, b)
    lo, hi = b.CornerMin(), b.CornerMax()
    return lo.X(), lo.Y(), lo.Z(), hi.X(), hi.Y(), hi.Z()


def section(shape, z, deflection=0.005):
    sec = BRepAlgoAPI_Section(shape, gp_Pln(gp_Pnt(0, 0, z), gp_Dir(0, 0, 1)))
    sec.Build()
    polylines = []
    ex = TopExp_Explorer(sec.Shape(), TopAbs_EDGE)
    while ex.More():
        edge = TopoDS.Edge(ex.Current())
        curve = BRepAdaptor_Curve(edge)
        disc = GCPnts_QuasiUniformDeflection(curve, deflection)
        if disc.IsDone():
            pts = [disc.Value(i) for i in range(1, disc.NbPoints() + 1)]
            polylines.append([(p.X(), p.Y()) for p in pts])
        ex.Next()
    loops, open_count = chain_polylines(polylines)
    return Section(loops, open_chains=open_count)


def rasterize(sec, box, res):
    x0, y0, x1, y1 = box
    nx, ny = int((x1 - x0) / res) + 1, int((y1 - y0) / res) + 1
    mask = np.zeros((ny, nx), dtype=bool)
    for lp in sec.loops:
        img = Image.new('1', (nx, ny), 0)
        ImageDraw.Draw(img).polygon([((x - x0) / res, (y - y0) / res) for x, y in lp.pts], fill=1)
        mask ^= np.array(img, dtype=bool)          # even-odd
    return mask


def contours(mask):
    """Loops of a raster region: material components + enclosed voids."""
    mat, n_mat = ndimage.label(mask, structure=np.ones((3, 3)))
    void, n_void = ndimage.label(~mask)
    border = set(np.unique(np.concatenate([void[0], void[-1], void[:, 0], void[:, -1]])))
    sizes = ndimage.sum(np.ones_like(void), void, range(1, n_void + 1))
    enclosed = sum(1 for i in range(1, n_void + 1) if i not in border and sizes[i - 1] > 4)
    msizes = ndimage.sum(np.ones_like(mat), mat, range(1, n_mat + 1))
    return int(sum(1 for s in msizes if s > 4)), enclosed


def analyse(mask, lw, res):
    r = 0.5 * 0.9 * lw / res                                     # 10 % margin for pixels
    to_void = ndimage.distance_transform_edt(mask)
    core = to_void > r
    kept = mask & (ndimage.distance_transform_edt(~core) <= r)    # opening of the material
    dropped = mask & ~kept
    # cuts narrower than a line width: void pixels whose void region is thin
    # (opening of the void removes them), excluding the outside margin
    to_mat = ndimage.distance_transform_edt(~mask)
    vcore = to_mat > r
    thin_void = ~mask & (ndimage.distance_transform_edt(~vcore) > r)
    return kept, dropped, thin_void


def blobs(bmask, res, x0, y0, min_px=6):
    lab, n = ndimage.label(bmask, structure=np.ones((3, 3)))
    out = []
    for i, sl in enumerate(ndimage.find_objects(lab), start=1):
        if sl is None:
            continue
        size = int((lab[sl] == i).sum())
        if size < min_px:
            continue
        ys, xs = sl
        out.append((round(x0 + xs.start * res, 2), round(y0 + ys.start * res, 2),
                    round(x0 + xs.stop * res, 2), round(y0 + ys.stop * res, 2), size))
    return out


def save_png(path, kept, dropped, thin_void, mask):
    img = np.full(kept.shape + (3,), 255, dtype=np.uint8)
    img[kept] = (150, 150, 150)
    img[dropped] = (230, 40, 40)
    img[thin_void & ~mask] = (40, 90, 230)
    Image.fromarray(img[::-1]).save(path)          # +Y up


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('step')
    ap.add_argument('--layer', type=float, default=0.2)
    ap.add_argument('--first', type=float, default=0.2)
    ap.add_argument('--line-width', type=float, default=0.4)
    ap.add_argument('--bottom', type=int, default=1)
    ap.add_argument('--res', type=float, default=0.03)
    ap.add_argument('--out', default='debug_layers')
    ap.add_argument('--layers', default='', help='comma separated layer numbers (1-based) to always draw')
    a = ap.parse_args()

    shape = load(a.step)
    xmin, ymin, zmin, xmax, ymax, zmax = bbox(shape)
    box = (xmin - 1, ymin - 1, xmax + 1, ymax + 1)
    os.makedirs(a.out, exist_ok=True)
    always = {int(s) for s in a.layers.split(',') if s.strip()}
    mids = []
    z0, z1 = zmin, zmin + a.first
    while (z0 + z1) / 2 < zmax - 0.01:
        mids.append((z0 + z1) / 2)
        z0, z1 = z1, z1 + a.layer
    print(f'part z {zmin:.2f}..{zmax:.2f} mm, {len(mids)} layers; checking layers {a.bottom + 1}..{len(mids)}')
    print('layer   z(mm)  CAD  slicer  wall-path  dropped-material  thin-cuts')
    for k, z in enumerate(mids):
        n = k + 1
        if n <= a.bottom:
            continue
        sec = section(shape, z)
        mask = rasterize(sec, box, a.res)
        kept, dropped, thin_void = analyse(mask, a.line_width, a.res)
        cad = len(sec.loops)
        m, v = contours(kept)
        slicer = m + v
        d_blobs = blobs(dropped, a.res, box[0], box[1])
        t_blobs = blobs(thin_void, a.res, box[0], box[1])
        # lost skin: dropped material strips longer than 1 mm (junction wedges are tiny)
        skin = [b for b in d_blobs if max(b[2] - b[0], b[3] - b[1]) > 1.0]
        wall = vasepath.wall_loops(sec, [], a.line_width)
        flag = cad != 1 or slicer != 1 or bool(skin) or wall not in (None, 1)
        if flag or n in always:
            save_png(os.path.join(a.out, f'layer_{n:03d}.png'), kept, dropped, thin_void, mask)
        if flag or n in always or n % 10 == 0:
            print(f'{n:5d} {z:7.2f} {cad:4d} {slicer:6d}  {str(wall):>6s}    {len(d_blobs):4d} spots      {len(t_blobs):4d}'
                  + ('   <-- differs' if flag else ''))
            if cad != 1 or slicer != 1:
                for b in d_blobs[:6]:
                    print(f'        dropped material x {b[0]}..{b[2]}  y {b[1]}..{b[3]}')
            for b in skin[:6]:
                print(f'        LOST SKIN (strip thinner than a line) x {b[0]}..{b[2]}  y {b[1]}..{b[3]}')
    print(f'images: {os.path.abspath(a.out)}')


if __name__ == '__main__':
    main()
