"""A second angular reader. It gets no ordinary template, delay or bearing."""

from hashlib import sha256
from math import acos, copysign, degrees, radians, sqrt
import argparse
import json
import numpy as np
from tempfile import TemporaryDirectory

from .measure import build, run, HERE
from .reader import ANGLE, UNIT, detect, smooth


def infer(pulse):
    y = smooth(pulse)
    first = detect(y)
    if first is None:
        return None
    axis = 30 * round(first["angle"] / 30)
    q = np.angle(ANGLE) - radians(axis)
    u = y[:, 1:] @ np.sin(q)
    v = y[:, 1:] @ np.sin(2 * q)
    crossings = np.where(np.abs(u) > 1e-5)[0]
    if len(crossings) == 0:
        return None
    i = int(crossings[0])
    if i <= first["at"] or i + 5 >= len(u):
        return None
    window = np.arange(i - 1, i + 4)
    du = (u[window + 1] - u[window - 1]) / 2
    if du @ du == 0:
        return None
    value = 2 / sqrt(6) * (du @ v[window]) / (du @ du)
    if abs(value) > 1:
        return None
    return dict(
        first=first["at"],
        axis=axis,
        crossing=i + 1,
        cosine=float(value),
        turn=copysign(degrees(acos(value)), u[i]),
    )


def measure():
    readings = {}
    ports = {}
    with TemporaryDirectory() as temp:
        exe = build(temp, False)
        for b in (30, 60):
            pair = np.vstack([run(exe, m, 180, b, 900) for m in (5, 6)])
            counts = np.rint(UNIT * pair).astype(np.int64)
            ports[str(b)] = counts
            readings[str(b)] = [infer(p) for p in counts]
    return dict(
        design_sha256=sha256((HERE / "ODD.md").read_bytes()).hexdigest(),
        source_sha256=sha256((HERE / "readings.json").read_bytes()).hexdigest(),
        r=180,
        cases=readings,
    ), ports


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    report, ports = measure()
    path = HERE / "odd.json"
    archive = HERE / "odd.npz"
    if parser.parse_args().verify:
        with np.load(archive) as saved:
            assert all(np.array_equal(v, saved[k]) for k, v in ports.items())
        assert json.loads(path.read_text()) == report
    else:
        path.write_text(json.dumps(report, indent=2) + "\n")
        np.savez_compressed(archive, **ports)
    print(report["cases"])
