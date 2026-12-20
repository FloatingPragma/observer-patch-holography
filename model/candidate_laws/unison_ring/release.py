"""Execute the full candidate and the two extended control pairs."""

import json
from hashlib import sha256
from pathlib import Path
import sys
import numpy as np
from ..unison import versions
from ..unison_loom.circuit_work import release as reference
from ..unison_loom.circuit_work.opening import Draws, require
from .law import settle, PERIOD
from .read import shifts

EXTRA = [
    (seed, direction, 256, run)
    for seed, direction in ((31100256, 1), (31101256, -1))
    for run in (True, False)
]
PANEL = reference.BOOKINGS + EXTRA


def execute(booking, service):
    seed, direction, n, run = booking
    draws = Draws(seed, direction, n, run)
    sample = settle(1, seed, draws=draws, service=service)
    require(draws.left == 0, "unfinished word")
    versions.audit(*sample)
    return sample


def paired(ring, old, k, first):
    """Common-noise calculation, using both full releases only after the readings."""
    require(ring[0] == old[0], "contact histories")
    if first is None:
        reference.compare(ring, old, hands=True)
        return None
    r, s = ring[1], old[1]
    for key in r:
        end = first if key == "close" else first + 1
        require(np.array_equal(r[key][:end], s[key][:end]), "prehistory")
    np.testing.assert_allclose(
        s["close"][first] - r["close"][first], k[first] * PERIOD, atol=1e-10, rtol=0
    )
    if first + 1 < len(k):
        for key in ("lo", "hi"):
            np.testing.assert_allclose(
                s[key][first + 1] - r[key][first + 1], k[first] * PERIOD, atol=1e-10, rtol=0
            )
    return dict(
        max_trace_error=float(np.max(abs(s["rate"] - r["rate"]))),
        changed_signs=int(np.count_nonzero(ring[2]["hand"] != old[2]["hand"])),
    )


def run(output, control, ld):
    output.mkdir()
    new = output / "ring"
    extra = output / "spindle"
    new.mkdir()
    extra.mkdir()
    reports = {"ring": [], "spindle": []}
    with reference.collider(ld) as service:
        for booking in PANEL:
            seed, direction, n, move = booking
            name = str(seed) + ("-circuit" if move else "-hold")
            if booking in EXTRA:
                base = reference.settle("spindle", booking, service)
                files = reference.save(base, extra / name)
                old = reference.load(extra / name)
            else:
                old = reference.load(control / name)
                files = {
                    f.name: sha256(f.read_bytes()).hexdigest() for f in (control / name).iterdir()
                }
            reference.compare(old, reference.settle("spindle", booking), hands=True)
            ordinary, k0 = shifts(old, booking)
            require(not k0.any(), "baseline fold")
            reports["spindle"].append(dict(booking=booking, files=files, **ordinary))
            trial = execute(booking, service)
            reference.compare(trial, execute(booking, None), hands=True)
            files = reference.save(trial, new / name)
            sample = reference.load(new / name)
            reference.compare(trial, sample, hands=True)
            measured, k = shifts(sample, booking)
            comparison = paired(sample, old, k, measured["first"])
            reports["ring"].append(
                dict(booking=booking, files=files, paired=comparison, **measured)
            )
            print(
                name,
                measured["first"],
                measured["contacts"],
                measured["walk_set"],
                measured["shift"],
                comparison,
                flush=True,
            )
    for key, rows in reports.items():
        doc = dict(
            law="Unison " + key.capitalize(),
            kernel=reference.PIN,
            numpy=np.__version__,
            releases=rows,
        )
        path = output / key / "manifest.json"
        path.write_text(
            json.dumps(doc, indent=2, allow_nan=False) + "\n", encoding="utf-8", newline="\n"
        )
        print(key, sha256(path.read_bytes()).hexdigest())


if __name__ == "__main__":
    print("Unison Ring and Unison Spindle. The final law remains open.")
    run(*map(Path, sys.argv[1:]))
