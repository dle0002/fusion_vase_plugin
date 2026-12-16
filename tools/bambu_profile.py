"""Turn a Bambu Studio preset export into a VaseContour settings file.

    python tools/bambu_profile.py "Bambu Lab H2D 0.4 nozzle.bbscfg.zip"
    python tools/bambu_profile.py bundle.bbscfg.zip --process aero-vase --out aero-vase.json
    python tools/bambu_profile.py bundle.bbscfg.zip --list

Input: a printer bundle exported from Bambu Studio (Export preset bundle,
.bbscfg.zip) or a single process preset (.json). With several process
presets in the bundle, the one with Spiral vase on is used unless --process
names another.

Output: a settings file with the slicer-related settings only (nozzle, line
width, layer heights, solid bottom layers, cut widths). Load it in the Vase
Contour dialog with "Load settings..."; pattern and other choices stay as they
are. No Fusion needed; standard Python 3 only.
"""
import argparse
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from vasecore import bambu, settings_file   # noqa: E402

LABELS = {
    'nozzle': ('Nozzle diameter', 'mm'),
    'line_width': ('Extrusion line width', 'mm'),
    'layer_height': ('Layer height', 'mm'),
    'first_layer_height': ('First-layer height', 'mm'),
    'bottom_layers': ('Solid bottom layers', ''),
    'connect_width': ('Connecting-cut width (minimum)', 'mm'),
    'struct_width': ('Structural cut width (minimum)', 'mm'),
}


def main():
    ap = argparse.ArgumentParser(description='Bambu Studio preset export -> VaseContour settings file')
    ap.add_argument('preset', help='.bbscfg.zip bundle or process preset .json')
    ap.add_argument('--process', help='process preset to use (name or part of it)')
    ap.add_argument('--out', help='settings file to write (default: <process preset>.vasecontour.json '
                                  'next to the input)')
    ap.add_argument('--list', action='store_true', help='only list the process presets in the bundle')
    a = ap.parse_args()

    try:
        if a.list:
            processes, printer = bambu.read_presets(a.preset)
            if printer:
                print(f'Printer: {printer.get("name", "?")}')
            for p, n in zip(processes, bambu.process_names(processes)):
                vase = ' (Spiral vase)' if bambu._value(p, 'spiral_mode') in ('1', 'true', True, 1) else ''
                print(f'  {n}{vase}')
            return 0
        fields, notes, _ = settings_file.load(a.preset, a.process)
    except (bambu.BambuError, OSError) as e:
        print(f'Error: {e}', file=sys.stderr)
        return 1

    processes, _ = bambu.read_presets(a.preset)
    used = bambu.process_names([bambu.pick_process(processes, a.process)])[0]
    out = a.out or os.path.join(os.path.dirname(os.path.abspath(a.preset)),
                                ''.join(c if c.isalnum() or c in ' -_.@' else '_' for c in used).strip()
                                + '.vasecontour.json')

    print('VaseContour settings:')
    for k, (label, unit) in LABELS.items():
        if k in fields:
            print(f'  {label:32s} {fields[k]:g} {unit}'.rstrip())
    print('Notes:')
    for n in notes:
        print(f'  - {n}')

    # Write only these settings, so loading the file keeps the user's other choices.
    import json
    data = {'format': settings_file.FORMAT, 'version': settings_file.VERSION,
            'source': f'{os.path.basename(a.preset)}: {used}', 'settings': fields}
    with open(out, 'w', encoding='utf-8') as fh:
        json.dump(data, fh, indent=2)
        fh.write('\n')
    print(f'Written: {out}')
    return 0


if __name__ == '__main__':
    sys.exit(main())
