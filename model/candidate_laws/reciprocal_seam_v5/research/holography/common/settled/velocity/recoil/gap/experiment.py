"""Fresh release records. The terminal questions commute. No intermediate position is used."""

import argparse
import json
from pathlib import Path
import re

import numpy as np
from scipy.linalg import expm

from .. import line
from . import source

HERE = Path(__file__).parent
OUTPUT = HERE / "counts.json"
SEED = 202612171930
N = 2**52
STOPS = (1, 2, 3, 7, 11, 16, 23, 41, 79, 128)
LDC = "bdc6d678ede93b2f9f143dc8f764bf515510fa3f"


def cases():
    for name, sizes in source.SIZES.items():
        for n in sizes:
            yield f"{name}{n}", source.entry(name, n)
        for mode in ("neutral", "steep", "bare"):
            yield f"{name}_{mode}", source.entry(name, sizes[-1], mode)


def columns(raw):
    a = np.zeros((len(raw), len(raw)), dtype=complex)
    for i, col in enumerate(raw):
        for j, x, y in col:
            a[j, i] = x+1j*y
    return a


def matrices(entry, native=None):
    steps = line.oph(entry)
    # On a split pulse the mark stays put. Its extra energy is a common phase.
    g = np.pi/4
    pulse = expm(-1j*np.array([[g, -g], [-g, g+1/108]]))
    hold = np.exp(-1j*np.arange(2)/108)
    if native is not None:
        actual = np.stack([columns(m) for m in native["line"]])
        split = columns(native["pulse"])
        phases = np.array([a+1j*b for a, b in native["holds"]])
        np.testing.assert_allclose(actual, steps, atol=3e-13, rtol=0)
        np.testing.assert_allclose(phases, hold, atol=3e-13, rtol=0)
        np.testing.assert_allclose(split/split[0, 0], pulse/pulse[0, 0], atol=3e-13, rtol=0)
        steps, pulse, hold = actual, split, phases
    return steps, pulse, hold


def records(entry, native):
    steps, pulse, hold = matrices(entry, native)
    n = len(steps[0])

    def clock(k):
        return abs((pulse @ (hold**k*pulse[:, 0]))[1])**2

    yield "single", [abs(pulse[1, 0])**2]
    yield "open", [clock(0)]
    initial = np.eye(n)[:, [0, 3]]
    v = initial
    for t in range(1, max(STOPS)+1):
        for step in steps:
            v = step @ v
        if t not in STOPS:
            continue
        p = clock(t*len(steps))
        for col, j in enumerate((0, 3)):
            # Disjoint terminal bins at the launch, in the far half or elsewhere.
            a = abs(v[:, col])**2
            left, right = a[j], a[n//2:].sum()
            yield f"{j}/{t}", np.outer([left, right, 1-left-right], [p, 1-p]).ravel()
    # Copy the position after the first list, including every answer.
    u = np.eye(n)
    for step in steps:
        u = step @ u
    yield "marked", [(abs(u)**2 @ abs(u[:, 3])**2)[3]]


def probabilities(row):
    # Round cumulative masses so a very small last bin stays nonnegative.
    p = np.append(row, 1-row[0]) if len(row) == 1 else np.asarray(row)
    assert min(p) >= -1e-11 and abs(p.sum()-1) < 1e-11
    edges = np.round(np.cumsum(p), 9)
    edges[-1] = 1.
    return np.diff(np.r_[0., edges])


def run(root=None):
    source_data = source.prepare(root)
    cases_by_name = dict(cases())
    native = (line.run(root, {"timed": list(cases_by_name.values())}) if root
              else [None]*len(cases_by_name))
    rng = np.random.default_rng(SEED)
    shots = {}
    for (name, entry), raw in zip(cases_by_name.items(), native, strict=True):
        visits = line.sector(entry).layers
        rows = {}
        for label, p in records(entry, raw):
            draws = rng.multinomial(2**46, probabilities(p), size=N >> 46)
            rows[label] = draws.sum(axis=0).tolist()
        shots[name] = dict(order=entry["order"], groups=[list(x) for x in visits], readings=rows)
    return dict(seed=SEED, trials=N, release=LDC, registration=line.register()["world"],
                level4=line.PIN, plans={k: source.plan(k) for k in source.SIZES},
                preparation=source_data, shots=shots)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ldc")
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    if args.write and not args.ldc:
        parser.error("Use a Collider checkout to generate the record.")
    data = run(args.ldc)
    if args.write:
        text = json.dumps(data, indent=2)
        text = re.sub(r"\[[\d.,\s-]+\]", lambda m: json.dumps(json.loads(m[0])), text)
        OUTPUT.write_text(text+"\n", encoding="utf-8", newline="\n")
    else:
        assert data == json.loads(OUTPUT.read_bytes())
