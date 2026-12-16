"""Print layer bands and adaptive choice of the layers that get planned."""
import bisect

from .section import TOL, sections_equivalent


class LayerStack:
    """Layer bands from the build plate (z = 0) to the part top, in mm.

    Slice planes are the band mid-heights, where the slicer samples.
    """

    def __init__(self, first_h, h, top_z, bottom_layers):
        self.bands = []
        z0, z1 = 0.0, first_h
        while (z0 + z1) * 0.5 < top_z - TOL:
            self.bands.append((z0, z1))
            z0, z1 = z1, z1 + h
        self.mids = [(a + b) * 0.5 for a, b in self.bands]
        self.top_z = top_z
        self.first_spiral = bottom_layers

    def __len__(self):
        return len(self.bands)

    @property
    def spiral_layers(self):
        return range(self.first_spiral, len(self.bands))

    def dz(self, i):
        """Height step from layer i-1 to layer i."""
        if i <= 0:
            return self.mids[0]
        return self.mids[i] - self.mids[i - 1]

    def layer_of_z(self, z):
        tops = [b for _, b in self.bands]
        return min(len(self.bands) - 1, max(0, bisect.bisect_left(tops, z)))

    def cut_bottom(self):
        """Z where cuts start: top of the solid bottom layers."""
        if self.first_spiral <= 0:
            return -0.5
        return self.bands[self.first_spiral - 1][1]


def choose_planned(stack, get_section, event_z=(), stride=10, is_cancelled=None):
    """Layer indices to plan explicitly.

    Samples every `stride` layers plus layers around geometry events (face
    starts/ends) and bisects between samples whose sections differ, down to
    single layers. Layers between two equivalent samples reuse the lower plan.
    """
    first, n = stack.first_spiral, len(stack)
    if first >= n:
        return []
    samples = set(range(first, n, max(1, stride)))
    samples.update((first, n - 1))
    for z in event_z:
        i = stack.layer_of_z(z)
        for j in (i - 1, i, i + 1):
            if first <= j < n:
                samples.add(j)
    planned = set(samples)
    ordered = sorted(samples)
    work = list(zip(ordered[:-1], ordered[1:]))
    while work:
        if is_cancelled is not None and is_cancelled():
            raise Cancelled()
        a, b = work.pop()
        if b - a <= 1:
            continue
        if sections_equivalent(get_section(a), get_section(b)):
            continue
        m = (a + b) // 2
        planned.add(m)
        work.append((a, m))
        work.append((m, b))
    return sorted(planned)


class Cancelled(Exception):
    pass
