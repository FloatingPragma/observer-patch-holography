"""Independently predict the controlled deposits from a saved release."""

from hashlib import sha256
import json
from pathlib import Path
import sys
import zipfile

import numpy as np
from ..unison import versions
from .forecast import prob
from .paths import check
from .records import mask, require
from .release import KERNEL, restore, run_case
from .slot import CHARGE
from .study import CASES, REMOTE, bookings, measure


def check_booking(sample, job):
    """Replay the supplied booking separately from any observer prediction."""
    log, tape, book = sample
    level, seed, arm, _ = job
    require((log["level"], log["seed"]) == (level, seed), "wrong booking")
    expected, meters, journal = run_case(*job, None)
    # Versions verifies the digest of the decompressed contacts. Compression
    # and the last bits of the numerical readings may differ across builds.
    require(dict(log, records=None) == dict(expected, records=None), "booking metadata")
    require(tape.keys() == meters.keys() and book.keys() == journal.keys(), "booking columns")
    for key, value in meters.items():
        actual = tape[key]
        require(actual.shape == value.shape and actual.dtype == value.dtype, "meter layout")
        if key == "lab":
            require(np.array_equal(actual, value), "booking apparatus")
        else:
            require(np.allclose(actual, value, atol=1e-8, rtol=0), "booking readings")
    for key in ("hand", "seal", "passes"):
        require(np.array_equal(book[key], journal[key]), "booking outcomes")
    # Recompute the archived commitments from the original full-precision values.
    with versions.active_reads(mask if arm in CHARGE else versions.load_changes):
        versions.audit(*sample)


def audit(root):
    data = json.loads((root / "manifest.json").read_bytes())
    require(data["kernel"] == KERNEL and data["law"] == "Unison Induction", "different release")
    groups = (
        ["ordinary", "repeat"]
        + [str(i) for i in range(len(CASES))]
        + [f"remote{i}" for i in range(len(REMOTE))]
    )
    index = {name: dict(enumerate(bookings(name))) for name in groups}
    worst = 0.0
    count = 0
    ordinary = 0
    for name, pin in data["releases"].items():
        group = name.split("-")[0]
        require(group in groups and Path(name).name == name, "need a full release")
        require(sha256((root / name).read_bytes()).hexdigest() == pin, "changed archive")
        with zipfile.ZipFile(root / name) as archive:
            samples = []
            forecast = []
            require(bool(archive.infolist()), "empty panel")
            for member in archive.infolist():
                key = int(Path(member.filename).stem)
                require(key in index[group], "duplicate or unexpected booking")
                job = index[group].pop(key)
                sample = restore(archive.read(member))
                check_booking(sample, job)
                if group == "ordinary":
                    ordinary += 1
                    continue
                _, _, arm, apparatus = job
                row = measure(sample, arm, apparatus)
                q = CHARGE[arm]
                x = row["x"] if "x" in row else row["pred"][q + 1]
                forecast.append(prob(x, q, erase=arm == "erased", omega=0 if arm == "idle" else None))
                samples.append(sample)
            if group == "ordinary":
                continue
            err = check(arm, samples, apparatus.delay, forecast)
            require(np.isfinite(err) and err < 1.0e-9, "independent path mismatch")
            worst = max(err, worst)
            count += len(samples)
    require(not any(index.values()), "missing samples")
    return dict(ordinary=ordinary, controlled=count, maximum_error=worst)


if __name__ == "__main__":
    print("Unison Induction. The final law remains open.")
    print(audit(Path(sys.argv[1])))
