"""Settle complete Arc spheres and fit only delivered observer reports."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import platform

import numpy as np
import scipy
from scipy.special import eval_legendre

from .. import geometry, law, receive, response, bands
from . import lines

# The first three blocks extend the published Arc seed sequence.
# Include every stop, including the ones too short for a spectrum.
RUNS = [(level, b + 1 + level) for level in range(5)
        for b in (1800, 2800, 3800, 41000)]


def read(log, tape, receipts):
    chart = geometry.chart(log["faces"])
    delta = float(bands.H * bands.SPEED / chart.radius)
    site = log["faces"][0][0]
    packet = tape["rate"]
    n = len(packet)
    if not n or packet[0, site, 3] <= 0 or np.count_nonzero(packet[:, :, 3]) != 1:
        raise ValueError("requires exactly one opening impulse")
    if 0 in log["final_loads"] and 2 in log["final_loads"]:
        raise ValueError("there is still a strict pair to repair")
    receive.loads(log, tape)
    train = min(64, n * 2 // 3)
    if n >= 72:
        train = 64
    out = dict(homes=len(log["faces"]), corners=len(chart.xyz), passes=n,
               strict=log["strict_repairs"], receipts=receipts, delta=delta,
               train=train, impulse=float(packet[0, site, 3]), lines=[], fits={},
               initial=np.bincount(log["initial_loads"], minlength=3).tolist(),
               final=np.bincount(log["final_loads"], minlength=3).tolist())
    x = chart.xyz @ chart.xyz[site]
    project = np.array([eval_legendre(i, x) for i in range(5)])
    project *= np.sqrt(chart.area / chart.area[site])
    reports = {key: packet[:, :, k] @ project.T / out["impulse"]
               for key, k in (("rate", 1), ("close", 2))}
    out["reports"] = {k: v.T.tolist() for k,v in reports.items()}
    if train < 12 or n - train < 8:
        out["reason"] = "short record"
        return out
    fits = out["fits"]
    for name, columns in reports.items():
        rows = []
        for ell, v in enumerate(columns.T):
            try:
                theta, a, early, late = response.fit(v, name == "close", train)
            except ValueError:
                break
            energy = theta / delta
            power = (ell + .5)*a/energy if name == "rate" else (2*ell+1)*a
            rows.append(dict(energy=energy, amplitude=a, power=power, early=early, late=late))
        fits[name] = rows
    degree = min(map(len, fits.values())) - 1
    if degree < 0:
        out["reason"] = "unresolved fundamental"
        return out
    out["lines"] = lines.read(fits, delta, ages=n, training=train, max_degree=degree)
    return out


def run(level, seed, dest):
    dest = Path(dest)
    if (level, seed) not in RUNS:
        raise ValueError("outside campaign")
    folder = dest / f"L{level}-{seed}"
    folder.mkdir(parents=True, exist_ok=False)
    law.acquire(level, seed, [(1, None, law.PULSE)], folder)
    log, tape, receipts = receive.both(seed, folder=folder)
    result = read(log, tape, receipts)
    result.update(level=level, seed=seed,
                  versions=dict(python=platform.python_version(), numpy=np.__version__,
                                scipy=scipy.__version__, machine=platform.machine()),
                  files={f.name: sha256(f.read_bytes()).hexdigest() for f in sorted(folder.iterdir())})
    (folder/"result.json").write_text(json.dumps(result, allow_nan=False)+"\n")
    print(level, seed, result["passes"], sum(row["valid"] for row in result["lines"]), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("level", type=int)
    parser.add_argument("seed", type=int)
    parser.add_argument("dest")
    args = parser.parse_args()
    run(args.level, args.seed, args.dest)
