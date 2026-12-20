"""Independently predict the controlled deposits from a saved release."""

from hashlib import sha256
import json
from pathlib import Path
import sys
import zipfile

import numpy as np
from .forecast import prob
from .paths import check
from .records import require
from .release import KERNEL, restore
from .slot import CHARGE
from .study import CASES, REMOTE, bookings, measure


def audit(root):
    data = json.loads((root / "manifest.json").read_bytes())
    require(data["kernel"] == KERNEL and data["law"] == "Unison Induction", "different release")
    groups = (
        ["repeat"] + [str(i) for i in range(len(CASES))] + [f"remote{i}" for i in range(len(REMOTE))]
    )
    index = {name: dict(enumerate(bookings(name))) for name in groups}
    worst = 0.0
    count = 0
    for name, pin in data["releases"].items():
        group = name.split("-")[0]
        if group == "ordinary":
            continue
        require(group in groups and Path(name).name == name, "need a full release")
        require(sha256((root / name).read_bytes()).hexdigest() == pin, "changed archive")
        with zipfile.ZipFile(root / name) as archive:
            samples = []
            forecast = []
            for member in archive.infolist():
                key = int(Path(member.filename).stem)
                level, seed, arm, apparatus = index[group].pop(key)
                sample = restore(archive.read(member))
                require((sample[0]["level"], sample[0]["seed"]) == (level, seed), "wrong booking")
                row = measure(sample, arm, apparatus)
                q = CHARGE[arm]
                x = row["x"] if "x" in row else row["pred"][q + 1]
                forecast.append(prob(x, q, erase=arm == "erased", omega=0 if arm == "idle" else None))
                samples.append(sample)
            require(bool(samples), "empty panel")
            err = check(arm, samples, apparatus.delay, forecast)
            require(np.isfinite(err) and err < 1.0e-9, "independent path mismatch")
            worst = max(err, worst)
            count += len(samples)
    require(not any(index.values()), "missing samples")
    return dict(controlled=count, maximum_error=worst)


if __name__ == "__main__":
    print("Unison Induction. The final law remains open.")
    print(audit(Path(sys.argv[1])))
