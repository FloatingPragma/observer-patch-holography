"""Two linear comparators carried through the actual transfer and stop."""

from pathlib import Path
import sys
import numpy as np
from ...unison_return_field.wave import digit
from ...unison_return_field.replay import release
from .. import law as base_law
from ..stop import law as stop
from . import bridge

LAW = "Unison Aperture dual"
WIDTH = stop.WIDTH + 12
PANELS = {"pilot": [(1, 63192)], "test": stop.PANELS["test"]}


def settings(panel):
    return [
        dict(level=l, seed=s, arm=a)
        for l, s in PANELS[panel]
        for a in ("aligned", "axial")
    ]


class Field(stop.Field):
    def __init__(self, *args):
        super().__init__(*args)
        self.watches_on_signals = []

    width = WIDTH

    def transport(self):
        # The meters and their signals stay together through each service.
        # The signal alone determines the order. The taps have no feedback.
        ordered = sorted(
            zip(self.group, self.watches_on_signals, strict=True),
            key=lambda p: self.key(p[0]),
        )
        moved = []
        self.watches_on_signals = []
        for signal, meter in ordered:
            self.active = meter
            moved.append(self.move(signal))
            self.watches_on_signals.append(meter)
        return moved

    def monitor_turn(self, turn=None):
        bridge.turn(self.active, turn)

    def monitor_piece(self, A, t, d, gain=None):
        bridge.run(
            self.active, A, t, d, np.ones(2) if gain is None else gain, self.check
        )

    def record(self, e):
        lab = super().record(e)
        # New charges enter only after transport.
        for signal in self.group[len(self.watches_on_signals) :]:
            self.watches_on_signals.append(bridge.pair(signal[4]))
        taps = np.zeros((len(self.i), 4))
        for (i, j, _, _, A, _), meter in zip(
            self.group, self.watches_on_signals, strict=True
        ):
            k, _ = self.ind[i, j]
            taps[k] += bridge.read(meter, A)
        out = np.zeros((len(self.home), 3, 4))
        out[self.i, self.port] = taps
        out[self.j, self.back] = taps
        self.rows[-1] = np.column_stack((lab, digit(out.reshape(len(self.home), 12))))
        return self.rows[-1]


def trial(name, level, seed, arm, service=None, reverse=False):
    return base_law.trial(name, level, seed, arm, service, reverse, apparatus=Field)


if __name__ == "__main__":
    root, ld = map(Path, sys.argv[1:3])
    root.mkdir(exist_ok=True, parents=True)
    for panel in sys.argv[3:] or PANELS:
        release(root / panel, ld, LAW, settings(panel), trial)
