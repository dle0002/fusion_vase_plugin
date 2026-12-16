# Vase Contour (Fusion add-in)

Fusion add-in that converts a BRep solid so every print layer has a single
contour, for printing with Bambu Studio's Spiral Vase mode. It plans thin
connecting slits (and an optional diagonal lattice or radial spokes), cuts them
into a copy of the body in a new component, re-checks every layer, and writes a
report.

See [the specification](Fusion_Vase_Contour_Addin_Spec.md) for the full behaviour.

## Install

Clone this repository into a folder named `VaseContour` (Fusion requires the
folder name to match `VaseContour.manifest` and `VaseContour.py`):

    git clone https://github.com/dle0002/fusion_vase_plugin.git VaseContour

Then add it in Fusion via Utilities > Add-Ins > Scripts and Add-Ins > + and
run **VaseContour**. The command appears as **Vase Contour**.

## Settings from Bambu Studio

The line width, layer heights and bottom layers must match the slicer profile
you print with. In the dialog, **Settings file > Load...** reads them directly
from a Bambu Studio preset bundle (*Export preset bundle*, `.bbscfg` or
`.bbscfg.zip`) or a process preset (`.json`), or loads a Vase Contour settings
file someone shared. **Save...** writes the current settings to share them.

### Example preset

[`Printer config bundle/VaseContour - Bambu H2D 0.4 nozzle - 0.25mm Spiral Vase.bbscfg`](<Printer config bundle/VaseContour - Bambu H2D 0.4 nozzle - 0.25mm Spiral Vase.bbscfg>)
is a Bambu Studio bundle with the printer preset *Bambu Lab H2D 0.4 nozzle* and
the process preset *0.25mm Spiral Vase @BBL H2D - VaseContour* (spiral vase,
0.25 mm layers, 0.47 mm walls, 2 bottom layers, gap closing radius 0, 50 mm/s).
It contains no filament presets. For another printer or nozzle, export your own
bundle and use it the same way.

### From model to print

1. In Fusion, open the design and run **Vase Contour**.
2. **Settings file > Load...** and pick the bundle above (or your own). This
   sets the layer heights, line width, cut widths, and the wall width and gap
   closing radius the result is checked with.
3. Select the body, set the print direction and run. With *Create result in:
   New file* the result is saved as a new design next to the source. A 3MF of
   the result and the report are written to `Documents\VaseContourReports`.
4. In Bambu Studio, **File > Import > Import Configs...** and pick the same
   bundle, then choose the printer *Bambu Lab H2D 0.4 nozzle* and the process
   *0.25mm Spiral Vase @BBL H2D - VaseContour*.
5. Open the 3MF from step 3, choose a filament, slice and print.

Without Fusion, the same conversion as a settings file:

    python tools/bambu_profile.py "Printer config bundle/VaseContour - Bambu H2D 0.4 nozzle - 0.25mm Spiral Vase.bbscfg"
    python tools/bambu_profile.py bundle.bbscfg.zip --list
    python tools/bambu_profile.py bundle.bbscfg.zip --process aero-vase --out aero-vase.json

The line width is the preset's outer wall width plus 0.03 mm, and cut widths
stay at least 0.05 mm wider than the gaps the slicer closes. Values a user
preset inherits from a system preset (not part of an export) are assumed from
Bambu's standard presets and listed in the output.

## Layout

- `commands/vaseContour/` - dialog (`entry.py`) and Fusion geometry calls (`fusion_ops.py`)
- `vasecore/` - pure-Python planning core (sections, routing, lattice, boxes, report)
- `lib/vendor/pyclipper/` - bundled Clipper binaries (Windows / macOS, Python 3.14) for the slicer wall-path check
- `tests/test_offline.py` - offline tests: `python -m tests.test_offline`
- `tools/inspect_step.py` - checks an exported STEP layer by layer (needs OCP, scipy, pillow)
- `tools/bambu_profile.py` - Bambu Studio preset export -> Vase Contour settings file (standard Python only)
