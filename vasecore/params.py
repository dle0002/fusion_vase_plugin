"""User settings (mm / degrees) and their validation."""
import json
import math

PATTERN_NONE = 'none'
LATTICE_TILT_DEG = 45.0  # diagonal lattice walls lean this far from the print axis
PATTERN_GRID = 'grid'
PATTERN_SPOKES = 'spokes'
# How radial spokes run going up
TWIST_NONE = 'none'     # straight, along the print direction
TWIST_ONE = 'one'       # turning about the axis in one direction
TWIST_BOTH = 'both'     # one spoke turning each way from every spoke position: a lattice
TWIST_MODES = (TWIST_NONE, TWIST_ONE, TWIST_BOTH)


class Settings:
    FIELDS = {
        'nozzle': 0.4,
        'line_width': 0.45,   # at least the slicer's outer wall line width (Bambu: 0.42)
        'layer_height': 0.2,
        'first_layer_height': 0.2,
        'bottom_layers': 3,
        'connect_width': 0.1,
        'struct_width': 0.1,
        # mm: on a layer, a connecting cut in the same place as one on the layer
        # below is chosen over a shorter one if it is at most this much longer
        # (fewer, taller cut boxes instead of a cut jumping around).
        'prefer_below': 5.0,
        'overhang_deg': 45.0,
        'pattern': PATTERN_NONE,
        'grid_spacing': 0.0,
        'rotation_deg': 0.0,
        'spoke_spacing_deg': 0.0,
        # Twist radial spokes about their axis going up, as fast as the
        # maximum new-cut overhang allows at the part's outermost radius:
        # TWIST_NONE, TWIST_ONE or TWIST_BOTH.
        'spoke_twist': TWIST_ONE,
        'flip_direction': False,
        # Bambu Studio's own settings, for the check of the result (bambu_check):
        # its outer wall line width and its slice gap closing radius.
        'slicer_wall_width': 0.42,
        'slice_closing_radius': 0.049,
        # Report how long each stage took (planning, cutting, checking).
        'report_timing': False,
    }

    def __init__(self, **kw):
        for k, v in self.FIELDS.items():
            setattr(self, k, kw.get(k, v))
        if isinstance(self.spoke_twist, bool):    # saved by the earlier on/off checkbox
            self.spoke_twist = TWIST_ONE if self.spoke_twist else TWIST_NONE
        # Radial axis centre in the local frame; set by the Fusion layer.
        self.spoke_center = kw.get('spoke_center')
        # Optional lattice wall direction in the slice plane, a unit (x, y) in
        # the local frame; set by the Fusion layer from a selection. When set,
        # only the two wall families running along it are cut (the diamonds
        # appear in the plane perpendicular to it); when None, both directions.
        self.lattice_dir = kw.get('lattice_dir')

    def to_dict(self):
        d = {k: getattr(self, k) for k in self.FIELDS}
        return d

    def snapshot(self):
        """Settings plus the per-run geometric choices, for reports."""
        d = self.to_dict()
        if self.pattern == PATTERN_GRID:
            d['lattice_dir'] = ('both directions' if self.lattice_dir is None else
                                f'({self.lattice_dir[0]:.4f}, {self.lattice_dir[1]:.4f}) in the slice plane')
        return d

    def to_json(self):
        return json.dumps(self.to_dict(), sort_keys=True)

    @classmethod
    def from_json(cls, text):
        try:
            data = json.loads(text)
        except (TypeError, ValueError):
            return cls()
        return cls(**{k: data[k] for k in cls.FIELDS if k in data})

    @property
    def stop_short(self):
        """Distance a structural cut stops before the next surface (spec 4)."""
        return self.line_width + 0.1

    def overhang_step(self, dz):
        """Largest sideways move of a new cut surface over a height step dz."""
        return dz * math.tan(math.radians(self.overhang_deg))

    @property
    def structural_enabled(self):
        if self.pattern == PATTERN_GRID:
            return self.grid_spacing > 0.0
        if self.pattern == PATTERN_SPOKES:
            return self.spoke_spacing_deg > 0.0
        return False

    def validate(self):
        """List of human-readable problems; empty when valid."""
        errs = []

        def finite(name, label):
            v = getattr(self, name)
            if not isinstance(v, (int, float)) or isinstance(v, bool) or not math.isfinite(v):
                errs.append(f'{label} must be a finite number.')
                return False
            return True

        for name, label in (('nozzle', 'Nozzle diameter'), ('line_width', 'Extrusion line width'),
                            ('layer_height', 'Layer height'), ('first_layer_height', 'First-layer height'),
                            ('connect_width', 'Connecting-cut width'), ('struct_width', 'Structural cut width'),
                            ('slicer_wall_width', 'Bambu outer wall width')):
            if finite(name, label) and getattr(self, name) <= 0.0:
                errs.append(f'{label} must be greater than 0 mm.')
        if not errs and self.slicer_wall_width > 3.0 * self.nozzle:
            # a typo here (e.g. 470 for 0.47) makes the check see no wall at all and report nothing
            errs.append(f'Bambu outer wall width {self.slicer_wall_width:g} mm is more than 3 times the nozzle '
                        f'({self.nozzle:g} mm): check the value (Bambu uses 0.42 mm for a 0.4 mm nozzle).')
        if finite('overhang_deg', 'Maximum new-cut overhang'):
            if not 0.0 < self.overhang_deg < 90.0:
                errs.append('Maximum new-cut overhang must be between 0° and 90° (exclusive).')
        if finite('prefer_below', 'Prefer the cut below') and self.prefer_below < 0.0:
            errs.append('"Prefer the cut below" cannot be negative (use 0 for always the shortest cut).')
        if finite('slice_closing_radius', 'Bambu gap closing radius') and self.slice_closing_radius < 0.0:
            errs.append('Bambu gap closing radius cannot be negative.')
        if not isinstance(self.bottom_layers, int) or self.bottom_layers < 0:
            errs.append('Solid bottom layers must be a whole number of 0 or more.')
        if finite('grid_spacing', 'Lattice spacing') and self.grid_spacing < 0.0:
            errs.append('Lattice spacing cannot be negative (use 0 to turn the lattice off).')
        if finite('spoke_spacing_deg', 'Spoke spacing'):
            if self.spoke_spacing_deg < 0.0:
                errs.append('Spoke spacing cannot be negative (use 0° to turn spokes off).')
            elif self.spoke_spacing_deg > 360.0:
                errs.append('Spoke spacing cannot be greater than 360°.')
        finite('rotation_deg', 'Pattern rotation')
        if self.pattern not in (PATTERN_NONE, PATTERN_GRID, PATTERN_SPOKES):
            errs.append('Unknown structural pattern.')
        if self.spoke_twist not in TWIST_MODES:
            errs.append('Unknown spoke twist.')
        if self.pattern == PATTERN_GRID and self.grid_spacing > 0.0:
            if self.grid_spacing < self.struct_width + self.line_width:
                errs.append('Lattice spacing must be at least the structural cut width plus one line width, or 0.')
            if self.overhang_deg < LATTICE_TILT_DEG - 1e-9:
                errs.append(f'The diagonal lattice leans {LATTICE_TILT_DEG:g}° from the print axis, so the '
                            f'maximum new-cut overhang must be at least {LATTICE_TILT_DEG:g}°.')
        return errs
