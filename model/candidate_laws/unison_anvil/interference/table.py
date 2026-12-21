"""An alternative with one real time and 48 possible orientations."""

import math
import sys
import json
from pathlib import Path
import numpy as np
from ...unison import observer
from ...unison_tally.meters import require
from ...unison_return_field.replay import label, two
from ...unison_loom.circuit_work.release import PIN, load, compare
from ...unison_aperture import law as base
from .. import law as anvil
from ..ledger import rows_at
from .routes import update, ZERO, ALL
from .law import LAW, settings

ORDER_ARMS = ("circle", "double", "alternate", "grouped")


class Table(anvil.Field):
    def __init__(self, info, name, arm, check, ends):
        super().__init__(info, name, "three", check, ends, mode="release")
        self.arm = arm
        self.registers = []

    def transport(self):
        ordered = sorted(
            zip(self.group, self.registers, strict=True), key=lambda p: self.key(p[0])
        )
        self.registers = []
        moved = []
        for pulse, (self.theta, self.frame) in ordered:
            k, _ = self.ind[pulse[0], pulse[1]]
            turn = self.turns[k, 3:, 3:].copy()
            flip = (
                self.arm != "blind"
                and self.frame[0] < 0
                and k not in self.attempt
                and self.control[k, 0] != 3
            )
            if flip:
                self.turns[k, 3:, 3:] = turn[::-1]
            new = self.move(pulse)
            if flip:
                self.turns[k, 3:, 3:] = turn
            if new is not None:
                moved.append(new)
                self.registers.append((self.theta, self.frame))
        return moved

    def crossing(self, i, j, dest, q, a, b):
        powers = super().crossing(i, j, dest, q, a, b)
        if powers is not None:
            x, y = map(self.home[j].index, (i, dest))
            self.frame = update(self.frame, x, y, self.arm)
        return powers

    def monitor_turn(self, turn=None):
        pass

    def monitor_piece(self, A, t, d, gain=None):
        self.theta += math.sqrt(max(0, (t - d) * (t + d)))

    def record(self, e):
        self.registers.extend([(0.0, ZERO)] * (len(self.group) - len(self.registers)))
        self.watches_on_signals = []
        for p, (theta, frame) in zip(self.group, self.registers, strict=True):
            a, b, c, d = frame
            v = np.array([a - 1j * d, c - 1j * b]) / math.sqrt(
                a * a + b * b + c * c + d * d
            )
            A = p[4]
            # Use the same readout ports. Only the two direct taps are exposed.
            ports = np.zeros((4, 2), complex)
            ports[0] = A[:, 0]
            ports[2] = A @ v
            self.watches_on_signals.append(ports * np.exp(1j * theta))
        return super().record(e)


def distinguish():
    # The next free turn reads only the sign. Refine the partition
    # by all six possible choices of incident and outgoing channels.
    classes = {q: int(q[0] < 0) for q in ALL}
    result = [len(set(classes.values()))]
    while True:
        index = {}
        for q in ALL:
            s = (
                classes[q],
                *(
                    classes[update(q, i, j, "native")]
                    for i in range(3)
                    for j in range(3)
                    if j != i
                ),
            )
            index[q] = s
        labels = {s: k for k, s in enumerate(sorted(set(index.values())))}
        if len(labels) == result[-1]:
            return result
        result.append(len(labels))
        classes = {q: labels[s] for q, s in index.items()}


def currents(sample):
    """Compare reports received at home 0 in each sender's own clock order."""
    _, tape, _, _ = observer.delivered(*sample, who=0, corner_bundle=True)
    rows = np.stack([rows_at(home, "release") for home in tape["lab"].swapaxes(0, 1)])
    contacts = rows[:, :, 6:84].reshape(*rows.shape[:2], 3, 26)
    return rows[:, :, 0], np.sign(contacts[:, :, :, 3])


def check_order(name, level, seed, arms):
    """Compare the two orders on the same booking and hand."""
    compare(arms["circle"], arms["alternate"], hands=True)
    compare(arms["double"], arms["grouped"], hands=True)
    a, x = currents(arms["alternate"])
    b, y = currents(arms["grouped"])
    require(np.array_equal(a, b), "pilot marks")
    require(np.any(x * y < 0), "no current reversal")
    original = anvil.trial(name, level, seed, "three", mode="release")
    require(np.array_equal(original[1]["lab"], arms["double"][1]["lab"]), "parent lab")


def check_table(root):
    for name in ("spindle", "loom"):
        parent = root / name
        rec = json.loads((parent / "manifest.json").read_bytes())
        require(
            rec["hand"] == name and rec["law"] == LAW and rec["kernel"] == PIN,
            "manifest",
        )
        pending = {}
        for spec, item in zip(settings(root.name), rec["releases"], strict=True):
            require(all(item[k] == v for k, v in spec.items()), "booking")
            old = load(parent / label(item))
            new = base.trial(
                name, item["level"], item["seed"], item["arm"], apparatus=Table
            )
            compare(old, new, hands=True)
            require(two(new) == item["receivers"], "receivers")
            print(name, label(item), "agree", flush=True)
            if spec["arm"] in ORDER_ARMS:
                booking = spec["level"], spec["seed"]
                pending.setdefault(booking, {})[spec["arm"]] = old
                if len(pending[booking]) == len(ORDER_ARMS):
                    check_order(name, *booking, pending.pop(booking))
                    print(name, *booking, "orders and parent agree", flush=True)
        require(not pending, "incomplete pilot")


if __name__ == "__main__":
    print(distinguish(), flush=True)
    for path in sys.argv[1:]:
        check_table(Path(path))
