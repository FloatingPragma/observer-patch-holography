"""A vacuum bit distinguishes frequency selection from passive loss at a fresh service."""

from argparse import ArgumentParser
from itertools import product
import json
from pathlib import Path

import numpy as np

from ....electric import repair_terms
from ...row_04.equal_visit import acquire
from ...row_04.quantum_flight.launch import Field

FILE = Path(__file__).with_name("result.json")
CUTS = (0, 3, 9, 26)
UNIT = 10**12
ETA = 0.02


def pp(p):
    return round(float(p) * UNIT)


def columns():
    seen = set()
    for i, j in product(range(7), repeat=2):
        norm = 0
        for x in repair_terms(i, j):
            idx = (x.left, x.right, x.collar)
            assert idx not in seen
            seen.add(idx)
            norm += x.amplitude**2
            if x.collar is not None:
                assert (i, j) in [(0, 6), (6, 0)] and x.left + x.right == 9
                assert 2 * abs(x.amplitude) == 1
            else:
                assert (i, j, x.flux) == (x.left, x.right, 0)
        assert norm == 1
    return len(seen)


def basis(a):
    w = np.abs(a) ** 2
    p, q, r = masses = [float(sum(w[i:j])) for i, j in zip(CUTS, CUTS[1:])]
    assert 2 * max(masses) < sum(masses)
    theta = np.arccos((r * r - p * p - q * q) / (2 * p * q))
    v = np.exp(1j * theta)
    z = np.repeat([1, v, -(p + q * v) / r], np.diff(CUTS))
    bright = a / np.linalg.norm(a)
    dark = bright * z
    assert np.max(abs(abs(z) - 1)) < 1e-14 and abs(np.vdot(a, dark)) < 1e-14
    return masses, np.angle(z), bright, dark


def trials(a, packets, arms, T):
    # The optional control acts on the moved branch before displacement.
    out = {}
    for name, f in packets.items():
        p = 0.0
        for shift, weight in arms:
            x = a if shift else np.zeros_like(a)
            if name == "vacuum":
                hit = 1.0
            else:
                y = T @ f if shift else f
                lost = max(0.0, 1.0 - np.vdot(y, y).real)
                hit = lost + abs(np.vdot(x, y)) ** 2
            p += weight * np.exp(-np.vdot(x, x).real) * hit
        out[name] = float(p)
    return out


def opening(f, key):
    arms = [(x.flux, float(x.amplitude**2)) for x in repair_terms(6, 0)]
    assert sorted(arms) == [(0, 0.25)] * 2 + [(3, 0.25)] * 2
    a = 3 * f.write[:, f.edges.index(key)]
    m, phases, b, d = basis(a)
    identity = np.eye(26)
    # Use 26 real incoming eigenlines. The detector never labels them.
    packets = dict(vacuum=None, matched=b, dark=d)
    packets.update(enumerate(identity))
    A = np.vdot(a, a).real
    assert A < 1
    tests = {}
    for label, v in {
        "ordinary": 0 * identity,
        "fast": identity[9:].T @ identity[9:],
        "hidden": np.outer(b, b.conj()),
    }.items():
        T = identity + (np.sqrt(1 - ETA) - 1) * v
        o = trials(a, packets, arms, T)
        inferred = -np.log(2 * o["vacuum"] - 1)
        avg = np.mean([o[i] for i in range(26)])
        delta = 26 * avg - inferred * np.exp(-inferred) / 2
        upper = 2 * np.exp(inferred) * delta / (1 - inferred)
        loss = np.trace(identity - T.conj().T @ T).real
        assert loss <= upper + 1e-12 and min(o.values()) >= -1e-13
        if label == "ordinary":
            assert abs(delta) < 1e-13 and o["dark"] < 1e-14
            ceiling = 0
        elif label == "hidden":
            # Loss along a saturates the trace bound on the reporting grid.
            # Ceil on a floating approximation can add a spurious second unit.
            assert abs(upper - ETA) < 0.5 / UNIT
            ceiling = pp(upper) + 1
        else:
            ceiling = int(np.ceil((upper + 1e-12) * UNIT))
        tests[label] = dict(
            vacuum=pp(o["vacuum"]),
            matched=pp(o["matched"]),
            dark=pp(o["dark"]),
            mixed=pp(avg),
            loss_trace=pp(loss),
            trace_ceiling=ceiling,
        )
    # Worst case absolute errors in both probability reports.
    err = 1e-6 + 1e-12
    m0 = -np.log(2 * (tests["ordinary"]["vacuum"] / UNIT - err) - 1)
    bound = 2 * np.exp(m0) * (26 + 1) * err / (1 - m0)
    return dict(
        owners=list(key),
        band_occupation=[pp(x) for x in m],
        angles=[pp(x) for x in phases[list(CUTS[:-1])]],
        spontaneous=pp(A * np.exp(-A) / 2),
        extra_energy=pp((f.nu * abs(a) ** 2).sum()),
        trace_limit=int(np.ceil(bound * UNIT)),
        tests=tests,
    )


def run(mounted=False):
    t, c, area, D, strict, digest = acquire.chart(1, mounted)
    assert strict == {(1, 3): 1, (10, 11): 1, (25, 66): 1}
    assert not (D @ c).nnz
    f = Field(c.toarray(), area, t.seams, 1)
    freq = -np.angle(f.phase)
    return dict(
        release=acquire.native.RELEASE,
        seed=2026120113,
        archive_sha256=digest,
        manifest_sha256=acquire.PINS[0],
        unit=UNIT,
        distinct_outputs=columns(),
        ends=list(CUTS[1:]),
        frequencies=[pp(x) for x in freq],
        loss=pp(ETA),
        error=pp(1e-6),
        readings=[opening(f, key) for key in strict],
    )


if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument("--write", action="store_true")
    parser.add_argument("--mounted", action="store_true")
    args = parser.parse_args()
    r = run(args.mounted)
    if args.write:
        FILE.write_text(json.dumps(r, indent=2) + "\n")
    assert r == json.loads(FILE.read_text())
    print("Three strict contacts, all 26 incident directions.")
