"""Settings files: share the add-in's settings, or take the slicer-related
ones from Bambu Studio presets.

An add-in settings file is JSON:
    {"format": "VaseContour settings", "version": 1, "source": "...",
     "settings": {"line_width": 0.45, "layer_height": 0.2, ...}}
Any subset of the settings may be given; the others keep their current values.
"""
import json
import zipfile

from . import bambu
from .params import Settings

FORMAT = 'VaseContour settings'
VERSION = 1
SLICER = 'bambu'
ADDIN = 'addin'
WIDTHS = ('connect_width', 'struct_width')
LEGACY = ('reuse_struct',)     # settings of earlier versions, ignored without a note


def save(path, settings, source=None):
    data = {'format': FORMAT, 'version': VERSION, 'settings': settings.to_dict()}
    if source:
        data['source'] = source
    with open(path, 'w', encoding='utf-8') as fh:
        json.dump(data, fh, indent=2, sort_keys=False)
        fh.write('\n')


def _coerce(name, value):
    default = Settings.FIELDS[name]
    if isinstance(default, bool):
        if isinstance(value, str):
            return value.strip().lower() in ('1', 'true', 'yes', 'on')
        return bool(value)
    if isinstance(default, int):
        return int(round(float(value)))
    if isinstance(default, float):
        return float(value)
    return str(value)


def load(path, process=None):
    """(settings dict, notes, kind) from an add-in settings file, a Bambu
    bundle (.bbscfg.zip) or a Bambu process preset (.json).

    kind is ADDIN or SLICER. process: name (or part of it) of the process
    preset to use from a bundle; by default the one with Spiral vase on.
    """
    if not zipfile.is_zipfile(path):
        with open(path, 'rb') as fh:
            raw = fh.read()
        try:
            data = json.loads(raw)
        except ValueError as e:
            raise bambu.BambuError(f'Not a settings file or Bambu preset ({e}).')
        if isinstance(data, dict) and (data.get('format') == FORMAT or
                                       (data and set(data) <= set(Settings.FIELDS))):
            fields = data.get('settings', data) if data.get('format') == FORMAT else data
            out, notes = {}, []
            for k, v in fields.items():
                if k not in Settings.FIELDS:
                    if k not in LEGACY:
                        notes.append(f'Ignored unknown setting "{k}".')
                    continue
                try:
                    out[k] = _coerce(k, v)
                except (TypeError, ValueError):
                    notes.append(f'Ignored "{k}": cannot read "{v}".')
            if data.get('source'):
                notes.insert(0, f'Source: {data["source"]}')
            return out, notes, ADDIN
    processes, printer = bambu.read_presets(path)
    chosen = bambu.pick_process(processes, process)
    out, notes = bambu.to_settings(chosen, printer)
    names = bambu.process_names(processes)
    used = bambu.process_names([chosen])[0]
    notes.insert(0, f'Bambu process preset: "{used}"' +
                 (f' (of {len(names)}: ' + ', '.join(f'"{n}"' for n in names) + ')' if len(names) > 1 else ''))
    return out, notes, SLICER


def merge(current, fields, kind):
    """Settings = current with `fields` applied. From slicer presets, cut
    widths are only raised to the minimum the slicer keeps open; wider cuts
    chosen by the user stay."""
    data = current.to_dict()
    for k, v in fields.items():
        if kind == SLICER and k in WIDTHS:
            v = max(v, data[k])
        data[k] = v
    merged = Settings(**data)
    merged.spoke_center = current.spoke_center
    merged.lattice_dir = current.lattice_dir
    return merged
