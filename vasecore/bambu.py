"""Bambu Studio presets -> add-in settings.

Reads an exported printer bundle (.bbscfg.zip, from Bambu Studio's
"Export preset bundle") or a single process preset (.json) and derives the
settings that must match the slicer: nozzle, line width, layer heights, solid
bottom layers and the smallest cut width the slicer keeps open.

User presets only store what differs from the system preset they inherit
from, and system presets are not part of an exported bundle. Missing values
are taken from Bambu's standard process presets (SYSTEM_DEFAULTS), and each
such assumption is listed in the notes.
"""
import json
import math
import re
import zipfile

# Values of Bambu's standard system process presets (0.4 mm nozzle), used for
# keys a user preset inherits. The layer height is read from the preset name
# ("0.20mm Standard @BBL ...") when the preset does not set it.
SYSTEM_DEFAULTS = {
    'initial_layer_print_height': 0.2,
    'bottom_shell_layers': 3,
    'outer_wall_line_width': 0.42,
    'slice_closing_radius': 0.049,
}
LINE_MARGIN = 0.03   # mm planned above the slicer's outer wall width (its outline simplification eats a little)
CUT_MARGIN = 0.05    # mm a cut stays wider than the gaps the slicer closes
MIN_CUT = 0.1        # mm, narrowest cut width suggested


class BambuError(Exception):
    pass


def _load_json(raw, name):
    try:
        return json.loads(raw)
    except ValueError as e:
        raise BambuError(f'{name} is not valid JSON ({e}).')


def read_presets(path):
    """(process presets, printer preset or None) from a .bbscfg.zip bundle or a preset .json."""
    if zipfile.is_zipfile(path):
        with zipfile.ZipFile(path) as z:
            names = z.namelist()
            if 'bundle_structure.json' in names:
                bundle = _load_json(z.read('bundle_structure.json'), 'bundle_structure.json')
                proc_names = bundle.get('process_config', [])
                printer_names = bundle.get('printer_config', [])
            else:
                proc_names = [n for n in names if n.startswith('process/') and n.endswith('.json')]
                printer_names = [n for n in names if n.startswith('printer/') and n.endswith('.json')]
            processes = [_load_json(z.read(n), n) for n in proc_names if n in names]
            printers = [_load_json(z.read(n), n) for n in printer_names if n in names]
        if not processes:
            raise BambuError('The bundle contains no process preset. Export the bundle with your vase-mode '
                             'process preset included.')
        return processes, (printers[0] if printers else None)
    with open(path, 'rb') as fh:
        data = _load_json(fh.read(), path)
    if not isinstance(data, dict):
        raise BambuError('Not a Bambu Studio preset.')
    if 'nozzle_diameter' in data and 'layer_height' not in data and 'print_settings_id' not in data:
        raise BambuError('This is a printer preset; load the process preset (or the whole bundle) instead.')
    return [data], None


def process_names(processes):
    return [p.get('name') or p.get('print_settings_id') or '(unnamed)' for p in processes]


def pick_process(processes, name=None):
    """The process preset named like `name` (substring, case-insensitive);
    otherwise the first with Spiral vase on; otherwise the first."""
    if name:
        hits = [p for p, n in zip(processes, process_names(processes)) if name.lower() in n.lower()]
        if not hits:
            raise BambuError(f'No process preset matches "{name}". Available: '
                             + ', '.join(process_names(processes)))
        return hits[0]
    for p in processes:
        if _value(p, 'spiral_mode') in ('1', 'true', True, 1):
            return p
    return processes[0]


def _value(preset, key):
    """A preset value; per-extruder lists give their first set entry."""
    v = preset.get(key)
    if isinstance(v, list):
        v = next((x for x in v if x not in (None, '', 'nil')), None)
    return v


def _number(preset, key, notes, label):
    v = _value(preset, key)
    if v is not None:
        try:
            return float(str(v).rstrip('%')), False
        except ValueError:
            notes.append(f'{label}: could not read "{v}"; using the Bambu standard value.')
    return float(SYSTEM_DEFAULTS[key]), True


def _ceil(v, step=0.01):
    return round(math.ceil(v / step - 1e-9) * step, 3)


def to_settings(process, printer=None):
    """(settings dict for the add-in, notes) from a process preset and an optional printer preset.

    Only the settings tied to the slicer are returned; pattern and cut
    choices stay as they are when the file is loaded into the dialog.
    """
    notes = []
    name = process.get('name') or process.get('print_settings_id') or 'process preset'
    assumed = []
    out = {}

    if printer is not None and _value(printer, 'nozzle_diameter') is not None:
        out['nozzle'] = float(_value(printer, 'nozzle_diameter'))
    else:
        m = re.search(r'(\d+(?:\.\d+)?)\s*nozzle', ' '.join([name, str(process.get('inherits', ''))]))
        if m:
            out['nozzle'] = float(m.group(1))

    lh = _value(process, 'layer_height')
    if lh is None:
        m = re.search(r'(\d+(?:\.\d+)?)\s*mm', ' '.join([name, str(process.get('inherits', ''))]))
        if not m:
            raise BambuError(f'"{name}" sets no layer height and its name does not contain one.')
        lh = m.group(1)
        assumed.append(f'layer height {float(lh):g} mm (from the preset name)')
    out['layer_height'] = float(lh)

    first, inh = _number(process, 'initial_layer_print_height', notes, 'First-layer height')
    out['first_layer_height'] = first
    if inh:
        assumed.append(f'first-layer height {first:g} mm')

    bottom, inh = _number(process, 'bottom_shell_layers', notes, 'Bottom shell layers')
    out['bottom_layers'] = int(round(bottom))
    if inh:
        assumed.append(f'{int(bottom)} bottom shell layers')

    wall, inh = _number(process, 'outer_wall_line_width', notes, 'Outer wall line width')
    if inh and _value(process, 'line_width') is not None:
        wall, inh = float(_value(process, 'line_width')), False
    if inh:
        assumed.append(f'outer wall line width {wall:g} mm')
    out['line_width'] = _ceil(wall + LINE_MARGIN)
    out['slicer_wall_width'] = wall
    notes.append(f'Line width {out["line_width"]:g} mm = outer wall {wall:g} mm + {LINE_MARGIN:g} mm margin, so '
                 f'no material beside a cut is narrower than the wall Bambu prints.')

    closing, inh = _number(process, 'slice_closing_radius', notes, 'Slice gap closing radius')
    if inh:
        assumed.append(f'slice gap closing radius {closing:g} mm')
    out['slice_closing_radius'] = closing
    min_cut = max(MIN_CUT, _ceil(2.0 * closing + CUT_MARGIN))
    out['connect_width'] = out['struct_width'] = min_cut
    if closing > 0.0:
        notes.append(f'Cut widths {min_cut:g} mm: Bambu closes gaps narrower than {2.0 * closing:g} mm '
                     f'(slice gap closing radius {closing:g} mm); cuts stay at least {CUT_MARGIN:g} mm wider. '
                     'Wider cuts are fine.')
    else:
        notes.append(f'Cut widths {min_cut:g} mm: the slice gap closing radius is 0, so Bambu closes no gaps. '
                     'Wider cuts are fine.')

    if _value(process, 'spiral_mode') not in ('1', 'true', True, 1):
        notes.append(f'"{name}" does not have Spiral vase turned on; turn it on in Bambu Studio before slicing.')
    if assumed:
        parent = process.get('inherits') or 'its system preset'
        notes.append(f'"{name}" inherits from "{parent}", which is not in the export; assumed Bambu standard '
                     'values for: ' + ', '.join(assumed) + '. Check them in Bambu Studio.')
    return out, notes
