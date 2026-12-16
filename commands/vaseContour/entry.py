import json
import math
import os
import traceback

import adsk.core
import adsk.fusion

from ...lib import fusionAddInUtils as futil
from ... import config
from ...vasecore.layers import Cancelled
from ...vasecore.params import Settings, PATTERN_NONE, PATTERN_GRID, PATTERN_SPOKES, TWIST_NONE, TWIST_ONE, TWIST_BOTH
from ...vasecore.report import STATUS_PASS, REASON_TEXT, OVERHANG_BRIDGE, format_seconds
from ...vasecore.supports import WHY as SUPPORT_WHY, PLACED as SUPPORT_PLACED
from ...vasecore import settings_file
from ...vasecore.bambu import BambuError
from . import fusion_ops

app = adsk.core.Application.get()
ui = app.userInterface

CMD_ID = f'{config.COMPANY_NAME}_{config.ADDIN_NAME}_vaseContour'
CMD_NAME = 'Vase Contour'
CMD_DESCRIPTION = ('Cut slits into a copy of a solid so every layer has one continuous outline '
                   'for Bambu Studio Spiral Vase mode.')
IS_PROMOTED = True

WORKSPACE_ID = 'FusionSolidEnvironment'
PANEL_ID = 'SolidScriptsAddinsPanel'
COMMAND_BESIDE_ID = 'ScriptsManagerCommand'
ICON_FOLDER = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'resources', '')

PATTERN_LABELS = [('None', PATTERN_NONE), ('Diagonal lattice (±45°)', PATTERN_GRID), ('Radial spokes', PATTERN_SPOKES)]
TWIST_LABELS = [('Straight', TWIST_NONE), ('Twist one way', TWIST_ONE), ('Twist both ways (lattice)', TWIST_BOTH)]
# the first one is the default
TARGET_LABELS = [('New file (same folder)', fusion_ops.TARGET_NEW_FILE),
                 ('This file (new component)', fusion_ops.TARGET_THIS_FILE)]

PALETTE_ID = f'{CMD_ID}_report'
SUPPORT_CMD_ID = f'{CMD_ID}_support'    # not in the toolbar: run from the report panel

local_handlers = []
_preview = []        # custom graphics groups showing the print direction while the dialog is open
_palette_handlers = []
_last_run = {}       # what the last run was given, to run it again with support ribs
_picked = []         # overhangs picked in the report panel, for the support command


def start():
    cmd_def = ui.commandDefinitions.addButtonDefinition(CMD_ID, CMD_NAME, CMD_DESCRIPTION, ICON_FOLDER)
    futil.add_handler(cmd_def.commandCreated, command_created)
    workspace = ui.workspaces.itemById(WORKSPACE_ID)
    panel = workspace.toolbarPanels.itemById(PANEL_ID)
    control = panel.controls.addCommand(cmd_def, COMMAND_BESIDE_ID, False)
    control.isPromoted = IS_PROMOTED
    support_def = ui.commandDefinitions.addButtonDefinition(
        SUPPORT_CMD_ID, 'Vase Contour: support overhangs',
        'Cut the last Vase Contour result again with support ribs under the overhangs picked in the report.',
        ICON_FOLDER)
    futil.add_handler(support_def.commandCreated, support_created)


def stop():
    palette = ui.palettes.itemById(PALETTE_ID)
    if palette:
        palette.deleteMe()
    workspace = ui.workspaces.itemById(WORKSPACE_ID)
    panel = workspace.toolbarPanels.itemById(PANEL_ID)
    control = panel.controls.itemById(CMD_ID)
    cmd_def = ui.commandDefinitions.itemById(CMD_ID)
    if control:
        control.deleteMe()
    if cmd_def:
        cmd_def.deleteMe()
    support_def = ui.commandDefinitions.itemById(SUPPORT_CMD_ID)
    if support_def:
        support_def.deleteMe()


# ----- dialog ------------------------------------------------------------------

def _length(inputs, iid, name, mm, tooltip=''):
    inp = inputs.addValueInput(iid, name, 'mm', adsk.core.ValueInput.createByString(f'{mm} mm'))
    inp.tooltip = tooltip
    return inp


def _angle(inputs, iid, name, deg, tooltip=''):
    inp = inputs.addValueInput(iid, name, 'deg', adsk.core.ValueInput.createByString(f'{deg} deg'))
    inp.tooltip = tooltip
    return inp


def command_created(args: adsk.core.CommandCreatedEventArgs):
    design = adsk.fusion.Design.cast(app.activeProduct)
    if design is None:
        ui.messageBox('Vase Contour needs an active Fusion design.')
        return
    s = fusion_ops.load_settings(design, Settings)
    cmd = args.command
    cmd.okButtonText = 'Generate'
    inputs = cmd.commandInputs

    body = inputs.addSelectionInput('body_sel', 'Solid body', 'Select one solid body')
    body.addSelectionFilter('SolidBodies')
    body.setSelectionLimits(1, 1)

    direction = inputs.addSelectionInput('dir_sel', 'Print direction',
                                         'Select an axis, straight edge, sketch line or the planar bed face')
    for f in ('ConstructionLines', 'LinearEdges', 'SketchLines', 'PlanarFaces'):
        direction.addSelectionFilter(f)
    direction.setSelectionLimits(1, 1)
    direction.tooltip = 'Axis/edge/line: points up. Planar face: the face that sits on the bed.'
    inputs.addBoolValueInput('flip', 'Flip direction', True, '', bool(s.flip_direction))
    info = inputs.addTextBoxCommandInput('dir_info', '', '', 2, True)
    info.isFullWidth = True

    target = inputs.addDropDownCommandInput('target', 'Create result in', adsk.core.DropDownStyles.TextListDropDownStyle)
    for i, (label, _) in enumerate(TARGET_LABELS):
        target.listItems.add(label, i == 0)
    target.tooltip = ('New file: the result is saved as a new design file in the same folder as this one, ready to '
                      'export for printing; this design stays unchanged. This file: the result is added to this '
                      'design as a new component.')

    g = inputs.addGroupCommandInput('print_grp', 'Print settings').children
    _length(g, 'nozzle', 'Nozzle diameter', s.nozzle, 'Recorded in the report.')
    _length(g, 'line_width', 'Extrusion line width', s.line_width,
            'Minimum material left beside a new cut. Set it to your Bambu Studio outer wall line width '
            '(default 0.42 mm for a 0.4 mm nozzle) or slightly more: necks narrower than the printed wall '
            "make the slicer's wall path jump.")
    _length(g, 'layer_h', 'Layer height', s.layer_height)
    _length(g, 'first_h', 'First-layer height', s.first_layer_height)
    g.addIntegerSpinnerCommandInput('bottom', 'Solid bottom layers', 0, 10000, 1, int(s.bottom_layers))

    g = inputs.addGroupCommandInput('cut_grp', 'Cuts').children
    _length(g, 'connect_w', 'Connecting-cut width', s.connect_width, 'Width of the slits that join holes to the outline.')
    _length(g, 'struct_w', 'Structural cut width', s.struct_width)
    _length(g, 'prefer_below', 'Prefer the cut below', s.prefer_below,
            'Connecting cuts are planned layer by layer, each as short as possible. If a cut can go in the same '
            'place as the connecting cut on the layer below, that one is chosen instead when it is at most this much '
            'longer than the shortest cut (fewer, taller cuts instead of a cut jumping around). 0: always the '
            'shortest cut.')
    _angle(g, 'overhang', 'Max new-cut overhang', s.overhang_deg, 'Measured from the print direction.')

    g = inputs.addGroupCommandInput('pat_grp', 'Structural pattern').children
    dd = g.addDropDownCommandInput('pattern', 'Pattern', adsk.core.DropDownStyles.TextListDropDownStyle)
    for label, value in PATTERN_LABELS:
        dd.listItems.add(label, value == s.pattern)
    _length(g, 'grid_sp', 'Lattice spacing', s.grid_spacing,
            'Distance between neighbouring parallel cut lines within a layer. 0 turns the lattice off. '
            'A target, not a guarantee.')
    ldir = g.addSelectionInput('lattice_dir_sel', 'Lattice direction',
                               'Optional: select a direction the lattice walls run along')
    for f in ('ConstructionLines', 'LinearEdges', 'SketchLines', 'PlanarFaces'):
        ldir.addSelectionFilter(f)
    ldir.setSelectionLimits(0, 1)
    ldir.tooltip = ('Optional. With a direction selected, only walls running along it are cut, so the '
                    'diamond lattice appears only in the plane perpendicular to it (e.g. X axis -> YZ plane). '
                    'A planar face uses its normal. Leave empty for both directions (YZ and XZ).')
    _angle(g, 'rotation', 'Pattern rotation', s.rotation_deg,
           'Lattice without a direction: turns the two wall directions about the print axis. '
           'Spokes: angle of the first spoke.')
    _angle(g, 'spoke_sp', 'Spoke spacing', s.spoke_spacing_deg, '0° turns spokes off. A target, not a guarantee.')
    twist = g.addDropDownCommandInput('spoke_twist', 'Spoke twist', adsk.core.DropDownStyles.TextListDropDownStyle)
    for label, value in TWIST_LABELS:
        twist.listItems.add(label, value == s.spoke_twist)
    twist.tooltip = ('Twist: the spokes turn about the radial axis going up, as fast as the maximum new-cut '
                     'overhang allows (the outermost point of each spoke moves sideways by the overhang limit per '
                     'layer, points further in by less). Both ways: every spoke position gets one spoke turning '
                     'each way; they cross halfway between positions and form a lattice about the axis. '
                     'Straight: spokes along the print direction.')
    axis = g.addSelectionInput('axis_sel', 'Radial axis', 'Select an axis parallel to the print direction')
    for f in ('ConstructionLines', 'LinearEdges', 'SketchLines', 'CylindricalFaces'):
        axis.addSelectionFilter(f)
    axis.setSelectionLimits(0, 1)

    g = inputs.addGroupCommandInput('bambu_grp', 'Bambu Studio (for the check)').children
    _length(g, 'slicer_wall', 'Outer wall line width', s.slicer_wall_width,
            "Bambu Studio's outer wall line width. The result is sliced the way Bambu does in vase mode and "
            'checked with this wall width. Loaded from a Bambu preset.')
    _length(g, 'closing', 'Slice gap closing radius', s.slice_closing_radius,
            "Bambu Studio's slice gap closing radius (Quality > Precision): gaps narrower than twice this are "
            'closed when slicing. Loaded from a Bambu preset.')

    g = inputs.addGroupCommandInput('file_grp', 'Settings file').children
    load = g.addBoolValueInput('load_file', 'Load settings', False, '', False)
    load.text = 'Load...'
    load.tooltip = ('Load settings from a file: a Vase Contour settings file (.json), a Bambu Studio preset bundle '
                    '(.bbscfg or .bbscfg.zip, from Export preset bundle) or a Bambu Studio process preset (.json). '
                    'From Bambu presets: nozzle, line width (outer wall + 0.03 mm), layer heights, bottom layers, '
                    'the narrowest cut width the slicer keeps open, and the outer wall width and gap closing '
                    'radius used to check the result.')
    save = g.addBoolValueInput('save_file', 'Save settings', False, '', False)
    save.text = 'Save...'
    save.tooltip = 'Save the current settings to a file to share them.'

    timing = inputs.addBoolValueInput('report_timing', 'Report timing', True, '', bool(s.report_timing))
    timing.tooltip = 'Report how long planning, cutting and checking took, in the final message and the report.'

    msg = inputs.addTextBoxCommandInput('msg', '', '', 3, True)
    msg.isFullWidth = True
    _update_visibility(inputs)
    _update_direction(inputs)

    futil.add_handler(cmd.execute, command_execute, local_handlers=local_handlers)
    futil.add_handler(cmd.inputChanged, command_input_changed, local_handlers=local_handlers)
    futil.add_handler(cmd.executePreview, command_preview, local_handlers=local_handlers)
    futil.add_handler(cmd.validateInputs, command_validate_input, local_handlers=local_handlers)
    futil.add_handler(cmd.destroy, command_destroy, local_handlers=local_handlers)


def _dropdown_value(inputs, iid, labels, default):
    item = inputs.itemById(iid).selectedItem
    for label, value in labels:
        if item is not None and item.name == label:
            return value
    return default


def _pattern_value(inputs):
    return _dropdown_value(inputs, 'pattern', PATTERN_LABELS, PATTERN_NONE)


def _update_visibility(inputs):
    pat = _pattern_value(inputs)
    inputs.itemById('grid_sp').isVisible = pat == PATTERN_GRID
    inputs.itemById('lattice_dir_sel').isVisible = pat == PATTERN_GRID
    # With a lattice direction selected, the rotation is not used.
    has_dir = inputs.itemById('lattice_dir_sel').selectionCount > 0
    inputs.itemById('rotation').isVisible = pat == PATTERN_SPOKES or (pat == PATTERN_GRID and not has_dir)
    inputs.itemById('spoke_sp').isVisible = pat == PATTERN_SPOKES
    inputs.itemById('spoke_twist').isVisible = pat == PATTERN_SPOKES
    inputs.itemById('axis_sel').isVisible = pat == PATTERN_SPOKES
    inputs.itemById('struct_w').isVisible = pat != PATTERN_NONE


def _clear_preview():
    while _preview:
        group = _preview.pop()
        try:
            if group.isValid:
                group.deleteMe()
        except Exception:
            pass


def _up_vector(inputs):
    """Selected print-up vector (world) including Flip, or None."""
    dir_ent = _selected(inputs, 'dir_sel')
    if dir_ent is None:
        return None
    try:
        up, _ = fusion_ops.direction_from_entity(dir_ent)
    except fusion_ops.SelectionError:
        return None
    if inputs.itemById('flip').value:
        up.scaleBy(-1.0)
    return up


def _update_direction(inputs):
    """Describe the selected print direction in the dialog. The viewport
    graphics are drawn in command_preview."""
    info = inputs.itemById('dir_info')
    up = _up_vector(inputs)
    if up is None:
        info.formattedText = 'Select the print direction to see it as an arrow in the viewport.'
        return
    text = f'<b>Prints upward along</b> {fusion_ops.describe_direction(up)} (world).'
    if _selected(inputs, 'body_sel') is not None:
        text += '<br>Viewport: blue = build plate, orange arrow = up.'
    else:
        text += '<br>Select the body to see the build plate and arrow.'
    info.formattedText = text


def command_preview(args: adsk.core.CommandEventArgs):
    """Draw the build plate and up arrow. Fusion rolls back everything done
    while the dialog is open each time it refreshes the preview, so the
    graphics must be (re)created here, not in inputChanged."""
    inputs = args.command.commandInputs
    _clear_preview()
    up = _up_vector(inputs)
    body = adsk.fusion.BRepBody.cast(_selected(inputs, 'body_sel'))
    design = adsk.fusion.Design.cast(app.activeProduct)
    if up is not None and body is not None and design is not None:
        try:
            _preview.append(fusion_ops.draw_direction_preview(design, body, up))
        except Exception:
            futil.log('Vase Contour: direction preview failed:\n' + traceback.format_exc())
    # Only a preview: OK still runs command_execute.
    args.isValidResult = False


def _read_settings(inputs):
    def mm(iid):
        return inputs.itemById(iid).value * fusion_ops.MM_PER_CM

    def deg(iid):
        return math.degrees(inputs.itemById(iid).value)

    return Settings(
        nozzle=mm('nozzle'), line_width=mm('line_width'), layer_height=mm('layer_h'),
        first_layer_height=mm('first_h'), bottom_layers=int(inputs.itemById('bottom').value),
        connect_width=mm('connect_w'), struct_width=mm('struct_w'), overhang_deg=deg('overhang'),
        prefer_below=mm('prefer_below'), pattern=_pattern_value(inputs), grid_spacing=mm('grid_sp'), rotation_deg=deg('rotation'),
        spoke_spacing_deg=deg('spoke_sp'), flip_direction=bool(inputs.itemById('flip').value),
        slicer_wall_width=mm('slicer_wall'), slice_closing_radius=mm('closing'),
        spoke_twist=_dropdown_value(inputs, 'spoke_twist', TWIST_LABELS, TWIST_ONE),
        report_timing=bool(inputs.itemById('report_timing').value))


# setting -> (input id, kind); the reverse of _read_settings
INPUTS = {
    'nozzle': ('nozzle', 'mm'), 'line_width': ('line_width', 'mm'), 'layer_height': ('layer_h', 'mm'),
    'first_layer_height': ('first_h', 'mm'), 'bottom_layers': ('bottom', 'int'),
    'connect_width': ('connect_w', 'mm'), 'struct_width': ('struct_w', 'mm'), 'overhang_deg': ('overhang', 'deg'),
    'prefer_below': ('prefer_below', 'mm'),
    'pattern': ('pattern', PATTERN_LABELS), 'grid_spacing': ('grid_sp', 'mm'), 'rotation_deg': ('rotation', 'deg'),
    'spoke_spacing_deg': ('spoke_sp', 'deg'), 'spoke_twist': ('spoke_twist', TWIST_LABELS),
    'flip_direction': ('flip', 'bool'), 'report_timing': ('report_timing', 'bool'),
    'slicer_wall_width': ('slicer_wall', 'mm'), 'slice_closing_radius': ('closing', 'mm'),
}


def _write_settings(inputs, s):
    """Show settings `s` in the dialog."""
    for name, (iid, kind) in INPUTS.items():
        inp, v = inputs.itemById(iid), getattr(s, name)
        if kind in ('mm', 'deg'):
            inp.expression = f'{v:g} {kind}'
        elif kind in ('int', 'bool'):
            inp.value = int(v) if kind == 'int' else bool(v)
        else:
            for label, value in kind:
                if value == v:
                    for item in inp.listItems:
                        if item.name == label:
                            item.isSelected = True
    _update_visibility(inputs)
    _update_direction(inputs)


def _load_file(inputs):
    dlg = ui.createFileDialog()
    dlg.title = 'Load Vase Contour settings'
    dlg.filter = ('Settings or Bambu Studio preset (*.json;*.zip;*.bbscfg);;Vase Contour settings (*.json);;'
                  'Bambu Studio preset bundle (*.bbscfg;*.zip);;All files (*.*)')
    if dlg.showOpen() != adsk.core.DialogResults.DialogOK:
        return
    try:
        fields, notes, kind = settings_file.load(dlg.filename)
        current = _read_settings(inputs)
    except (BambuError, OSError, ValueError) as e:
        ui.messageBox(f'Could not load {os.path.basename(dlg.filename)}:\n{e}', CMD_NAME)
        return
    _write_settings(inputs, settings_file.merge(current, fields, kind))
    what = 'Bambu Studio preset' if kind == settings_file.SLICER else 'settings file'
    lines = [f'Loaded {len(fields)} setting(s) from the {what} {os.path.basename(dlg.filename)}.']
    if kind == settings_file.SLICER:
        lines.append('Cut widths were only raised, never lowered.')
    ui.messageBox('\n'.join(lines + [''] + [f'- {n}' for n in notes]), CMD_NAME)


def _save_file(inputs):
    try:
        s = _read_settings(inputs)
    except (RuntimeError, ValueError):
        ui.messageBox('Fix the invalid values in the dialog before saving.', CMD_NAME)
        return
    dlg = ui.createFileDialog()
    dlg.title = 'Save Vase Contour settings'
    dlg.filter = 'Vase Contour settings (*.json)'
    dlg.initialFilename = 'vasecontour settings.json'
    if dlg.showSave() != adsk.core.DialogResults.DialogOK:
        return
    design = adsk.fusion.Design.cast(app.activeProduct)
    try:
        settings_file.save(dlg.filename, s, source=f'saved from {design.rootComponent.name}' if design else None)
    except OSError as e:
        ui.messageBox(f'Could not save:\n{e}', CMD_NAME)


def _selected(inputs, iid):
    sel = inputs.itemById(iid)
    return sel.selection(0).entity if sel.selectionCount > 0 else None


def _problems(inputs):
    """Everything that blocks Generate, as user-facing sentences."""
    errs = []
    for iid in ('nozzle', 'line_width', 'layer_h', 'first_h', 'connect_w', 'struct_w', 'prefer_below', 'overhang',
                'slicer_wall', 'closing',
                'grid_sp', 'rotation', 'spoke_sp'):
        if not inputs.itemById(iid).isValidExpression:
            errs.append(f'"{inputs.itemById(iid).name}" is not a valid value.')
    if errs:
        return errs
    s = _read_settings(inputs)
    errs.extend(s.validate())
    if _selected(inputs, 'body_sel') is None:
        errs.append('Select one solid body.')
    dir_ent = _selected(inputs, 'dir_sel')
    up = None
    if dir_ent is None:
        errs.append('Select the print direction: an axis, straight edge, sketch line or planar bed face.')
    else:
        try:
            up, _ = fusion_ops.direction_from_entity(dir_ent)
        except fusion_ops.SelectionError as e:
            errs.append(str(e))
    if s.pattern == PATTERN_GRID and up is not None:
        ld = _selected(inputs, 'lattice_dir_sel')
        if ld is not None:
            try:
                fusion_ops.lattice_dir_from_entity(ld, up)
            except fusion_ops.SelectionError as e:
                errs.append(str(e))
    if s.pattern == PATTERN_SPOKES and s.spoke_spacing_deg > 0:
        ax = _selected(inputs, 'axis_sel')
        if ax is None:
            errs.append('Radial spokes need a radial axis.')
        elif up is not None:
            try:
                _, adir = fusion_ops.axis_from_entity(ax)
                fusion_ops.check_parallel(adir, up)
            except fusion_ops.SelectionError as e:
                errs.append(str(e))
    return errs


def command_input_changed(args: adsk.core.InputChangedEventArgs):
    changed = args.input
    # args.inputs only holds the changed input's group; look up through the command.
    inputs = changed.parentCommand.commandInputs
    if changed.id in ('pattern', 'lattice_dir_sel'):
        _update_visibility(inputs)
    if changed.id in ('body_sel', 'dir_sel', 'flip'):
        _update_direction(inputs)
    if changed.id == 'body_sel' and changed.selectionCount == 1:
        inputs.itemById('dir_sel').hasFocus = True
    if changed.id == 'load_file':
        _load_file(inputs)
    elif changed.id == 'save_file':
        _save_file(inputs)


def command_validate_input(args: adsk.core.ValidateInputsEventArgs):
    inputs = args.firingEvent.sender.commandInputs
    errs = _problems(inputs)
    inputs.itemById('msg').text = '\n'.join(errs)
    args.areInputsValid = not errs


def command_execute(args: adsk.core.CommandEventArgs):
    inputs = args.command.commandInputs
    design = adsk.fusion.Design.cast(app.activeProduct)
    errs = _problems(inputs)
    if errs:
        ui.messageBox('\n'.join(errs), CMD_NAME)
        return
    settings = _read_settings(inputs)
    # Resolve every selection before touching the design: any design change
    # (even writing an attribute) can invalidate the selected entities.
    try:
        body = adsk.fusion.BRepBody.cast(_selected(inputs, 'body_sel'))
        up, dir_text = fusion_ops.direction_from_entity(_selected(inputs, 'dir_sel'))
        if settings.flip_direction:
            up.scaleBy(-1.0)
        axis = None
        if settings.pattern == PATTERN_SPOKES and settings.spoke_spacing_deg > 0:
            axis = fusion_ops.axis_from_entity(_selected(inputs, 'axis_sel'))
        lattice_dir = None
        ld = _selected(inputs, 'lattice_dir_sel')
        if settings.pattern == PATTERN_GRID and ld is not None:
            lattice_dir = fusion_ops.lattice_dir_from_entity(ld, up)
    except fusion_ops.SelectionError as e:
        ui.messageBox(str(e), CMD_NAME)
        return
    if body is None:
        ui.messageBox('Select one solid body.', CMD_NAME)
        return
    target = _dropdown_value(inputs, 'target', TARGET_LABELS, fusion_ops.TARGET_NEW_FILE)
    _clear_preview()
    _last_run.clear()
    _last_run.update(design=design, body=body.entityToken, up=up, dir_text=dir_text, settings=settings, axis=axis,
                     lattice_dir=lattice_dir, target=target, result=None)
    try:
        comp, status, summary, path = fusion_ops.run(ui, design, body, up, dir_text, settings, axis, lattice_dir,
                                                     target=target)
        fusion_ops.save_settings(design, settings)
    except Cancelled:
        ui.messageBox('Cancelled. Nothing was created.', CMD_NAME)
        return
    except Exception:
        futil.handle_error('Vase Contour')
        ui.messageBox('Vase Contour failed:\n' + traceback.format_exc(), CMD_NAME)
        return
    _last_run['result'] = _occurrence_token(design, comp)
    _report_result(comp, status, summary, path)


def _occurrence_token(design, comp):
    """Token of the result's occurrence in `design`; None when the result is a file of its own."""
    if comp.parentDesign != design:
        return None
    try:
        occs = design.rootComponent.allOccurrencesByComponent(comp)
        return occs.item(0).entityToken if occs.count else None
    except Exception:
        return None


def _report_result(comp, status, summary, path):
    """The summary message after a run; offers the report page."""
    lines = [f'<b>{status}</b>']
    new_file = summary.get('new_file')
    if new_file is None:
        lines.append(f'New component: {comp.name}')
    elif new_file['not_saved']:
        lines.append(f'<b>New file "{new_file["name"]}" is open but not saved</b>: {new_file["not_saved"]}. '
                     'Save it yourself (File > Save).')
    else:
        lines.append(f'New file: {new_file["name"]}, saved in the folder "{new_file["folder"]}"')
    if status != STATUS_PASS:
        problems = summary.get('problem_list', [])
        lines.append('Errors (what Bambu Studio would leave out):')
        for (a, b, codes), (z0, z1, _) in list(zip(problems, summary.get('problem_ranges', [])))[:8]:
            where = f'layer {a + 1}' if a == b else f'layers {a + 1}–{b + 1}'
            why = '; '.join(REASON_TEXT.get(c, c) for c in codes)
            lines.append(f'&nbsp;&nbsp;{where} (z {z0:.2f}–{z1:.2f} mm): {why}')
            first = summary.get('first_finding', {}).get(f'{a}-{b}')
            if first:
                lines.append(f'&nbsp;&nbsp;&nbsp;&nbsp;→ {first}')
        if len(problems) > 8:
            lines.append(f'&nbsp;&nbsp;... and {len(problems) - 8} more (see report)')
    if summary.get('warning_ranges'):
        lines.append(f'{summary["warning_ranges"]} warning range(s): see report.')
    if summary.get('overhang_ranges'):
        n_long = summary['long_overhangs']
        lines.append(f'Overhangs (wall printed over nothing): {n_long} longer than {OVERHANG_BRIDGE:g} mm '
                     f'({summary["internal_overhangs"]} on holes or connecting cuts), '
                     f'{summary["overhang_ranges"] - n_long} shorter: see report (tick them there to add '
                     'support ribs).')
    if summary.get('support_layers'):
        left = summary['support_left']
        lines.append(f'Support ribs: {summary["support_cuts"]} under {summary["support_layers"]} picked '
                     f'layer(s)' + (f'; {left} layer(s) could not be held everywhere (see report)' if left else '')
                     + '.')
        for li, held, points, outcomes in summary.get('support_layer_list', [])[:8]:
            why = max(((n, c) for c, n in outcomes.items() if c != SUPPORT_PLACED), default=None)
            text = f'&nbsp;&nbsp;layer {li + 1}: {held} of {points} rib(s) placed'
            if why is not None:
                text += f'; mostly not held because: {SUPPORT_WHY.get(why[1], why[1])}'
            lines.append(text)
        if summary.get('support_log'):
            lines.append(f'&nbsp;&nbsp;Every rib point and why: {summary["support_log"]}')
    lines.append(f'Pattern cuts: {summary["structural_cuts"]}, extended into holes: {summary["bridges"]}, '
                 f'connecting slits: {summary["connecting_slits"]}, exterior openings: '
                 f'{summary["exterior_openings"]}, boolean failures: {summary["boolean_failures"]}')
    if summary.get('timings'):
        lines.append('Timing:')
        for stage, seconds in summary['timings']:
            indent = '&nbsp;' * (4 if stage.startswith(' ') else 2)   # sub-stages are indented
            lines.append(f'{indent}{stage.strip()}: {format_seconds(seconds)}')
    lines.append(f'Report: {path}')
    if summary.get('mesh'):
        lines.append(f'Checked on the exported 3MF (load it into Bambu Studio): {summary["mesh"]}')
    else:
        lines.append('<b>The result was not checked</b> (the 3MF could not be exported or read; see the report).')
    view = summary.get('report_view')
    if not view:
        ui.messageBox('<br>'.join(lines), CMD_NAME)
        return
    lines += ['', '<b>Show the details?</b> (errors, warnings and overhangs by layer, with pictures)']
    answer = ui.messageBox('<br>'.join(lines), CMD_NAME, adsk.core.MessageBoxButtonTypes.YesNoButtonType,
                           adsk.core.MessageBoxIconTypes.QuestionIconType)
    if answer == adsk.core.DialogResults.DialogYes:
        _show_report(view)


def _show_report(html_path):
    """Show the report page (HTML next to the text report) in a Fusion palette."""
    url = html_path.replace('\\', '/')
    try:
        palette = ui.palettes.itemById(PALETTE_ID)
        if palette:
            palette.htmlFileURL = url
        else:
            palette = ui.palettes.add(PALETTE_ID, 'Vase Contour: report', url, True, True, True, 1000, 720)
            palette.dockingState = adsk.core.PaletteDockingStates.PaletteDockStateFloating
            futil.add_handler(palette.incomingFromHTML, _palette_message, local_handlers=_palette_handlers)
        palette.isVisible = True
    except Exception:
        futil.log('Vase Contour: report palette failed:\n' + traceback.format_exc())
        ui.messageBox(f'Could not open the report page in Fusion. Open this file in a browser:<br>{html_path}',
                      CMD_NAME)


def _palette_message(args: adsk.core.HTMLEventArgs):
    """The report panel asks for support ribs under the picked overhangs."""
    if args.action != 'support':
        return
    try:
        _picked[:] = json.loads(args.data).get('targets', [])
    except ValueError:
        futil.log(f'Vase Contour: support request from the report could not be read: {args.data[:200]}')
        return
    layers = sorted({int(m[0]) + 1 for t in _picked for m in t.get('members', ())})
    futil.log(f'Vase Contour: support requested for {len(_picked)} overhang(s) on layer(s) {layers}')
    args.returnData = 'ok'
    ui.commandDefinitions.itemById(SUPPORT_CMD_ID).execute()


def support_created(args: adsk.core.CommandCreatedEventArgs):
    # no inputs: Fusion runs the command right away
    futil.add_handler(args.command.execute, support_execute, local_handlers=local_handlers)
    futil.add_handler(args.command.destroy, command_destroy, local_handlers=local_handlers)


def support_execute(args: adsk.core.CommandEventArgs):
    """Cut the last run's body again with support ribs under the picked overhangs."""
    targets = list(_picked)
    _picked.clear()
    if not targets:
        futil.log('Vase Contour: support command ran with no picked overhangs')
        return
    if not _last_run:
        ui.messageBox('Run Vase Contour first: support ribs are added to the last run of this session.', CMD_NAME)
        return
    # the design the last run started from: with a new file as the result, that is no longer the active one
    design = _last_run['design']
    try:
        found = design.findEntityByToken(_last_run['body'])
    except Exception:    # its document was closed
        found = None
    body = adsk.fusion.BRepBody.cast(found[0]) if found else None
    if body is None:
        ui.messageBox('The body of the last run is gone; run Vase Contour again.', CMD_NAME)
        return
    run = _last_run
    try:
        comp, status, summary, path = fusion_ops.run(ui, design, body, run['up'], run['dir_text'], run['settings'],
                                                     run['axis'], run['lattice_dir'], supports=targets,
                                                     target=run['target'])
    except Cancelled:
        ui.messageBox('Cancelled. Nothing was created.', CMD_NAME)
        return
    except Exception:
        futil.handle_error('Vase Contour')
        ui.messageBox('Vase Contour failed:\n' + traceback.format_exc(), CMD_NAME)
        return
    # the new result replaces the previous one in view (hidden, not deleted)
    if run.get('result'):
        old = design.findEntityByToken(run['result'])
        occ = adsk.fusion.Occurrence.cast(old[0]) if old else None
        if occ is not None:
            occ.isLightBulbOn = False
    run['result'] = _occurrence_token(design, comp)
    _report_result(comp, status, summary, path)


def command_destroy(args: adsk.core.CommandEventArgs):
    global local_handlers
    _clear_preview()
    app.activeViewport.refresh()
    local_handlers = []
