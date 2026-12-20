"""Store the lifted electric field as a matrix remainder and integral periods.

Each simulation runs from its own inputs. The paired comparison happens
only after both archives have been committed and delivered.
"""

from pathlib import Path
import sys
import json
from hashlib import sha256
import numpy as np
from ..unison import versions
from ..unison_loom import law
from ..unison_loom.connection import H, Y, central, drift
from ..unison_loom.circuit_work.opening import Draws, require
from ..unison_loom.circuit_work.release import collider, compare, save, load, PIN
from ..unison_spindle.law import Spindle
from .law import Ring, PERIOD
from .release import PANEL
from .read import shifts


class Lift(Ring):
    remove = False

    def __init__(self, info):
        super().__init__(info)
        self.winding = np.zeros(len(self.ends), np.int64)
        self.residue = np.zeros((len(self.ends), 5, 5), complex)

    def field(self):
        return self.residue + (PERIOD * self.winding[:, None, None]) * Y

    def step(self, u, e, flux, gradient=None):
        require(np.array_equal(self.field(), e), "broken lift")
        if gradient is None:
            gradient = self.force(u)
        trial = self.residue + flux[:, None, None] * Y - H * gradient
        carry = np.rint(central(trial) / PERIOD).astype(np.int64)
        self.residue = trial - PERIOD * carry[:, None, None] * Y
        self.winding += carry
        if self.remove:
            self.winding -= self.reduce(central(self.field())).astype(np.int64)
        return u @ drift(self.residue), self.field()


class Compact(Lift):
    remove = True


def execute(booking, field, service):
    seed, direction, n, run = booking
    draws = Draws(seed, direction, n, run)
    sample = law.simulate(
        1, seed, exchange=Spindle, hand_stream=638, collider=service, draws=draws, mesh_type=field
    )
    require(not draws.left, "unfinished")
    versions.audit(*sample)
    return sample


def compare_lifts(original, revised, k):
    log, a, x = original
    other, b, y = revised
    require(log == other, "changed route")
    require(np.array_equal(a["rate"], b["rate"]), "changed loops")
    require(np.array_equal(x["hand"], y["hand"]), "changed signs")
    offset = k.cumsum(0) * PERIOD
    for field in ("lo", "hi", "close"):
        expected = offset if field == "close" else offset - k * PERIOD
        np.testing.assert_allclose(a[field] - b[field], expected, atol=2.0e-10, rtol=0)


def run(root, ld):
    root.mkdir()
    books = {"spindle": [], "ring": []}
    for name in books:
        (root / name).mkdir()
    with collider(ld) as service:
        for booking in PANEL:
            if booking[2] < 128 or not booking[-1]:
                continue
            pair = []
            for name, field in (("spindle", Lift), ("ring", Compact)):
                sample = execute(booking, field, service)
                compare(sample, execute(booking, field, None), hands=True)
                folder = root / name / str(booking[0])
                files = save(sample, folder)
                archived = load(folder)
                compare(sample, archived, hands=True)
                score, k = shifts(archived, booking)
                require(name == "ring" or not k.any(), "reference")
                books[name].append(dict(booking=booking, files=files, **score))
                pair.append(archived)
                print(
                    name,
                    booking,
                    score["first"],
                    score["contacts"],
                    score["shift"],
                    score["walk_set"],
                    flush=True,
                )
            compare_lifts(*pair, k)
    for name, rows in books.items():
        doc = dict(
            law="Unison " + name.capitalize(), kernel=PIN, numpy=np.__version__, releases=rows
        )
        output = root / name / "manifest.json"
        output.write_text(
            json.dumps(doc, indent=2, allow_nan=False) + "\n", encoding="utf-8", newline="\n"
        )
        print(name, sha256(output.read_bytes()).hexdigest())


if __name__ == "__main__":
    print("Unison Spindle and Unison Ring. The final law remains open.")
    run(*map(Path, sys.argv[1:]))
