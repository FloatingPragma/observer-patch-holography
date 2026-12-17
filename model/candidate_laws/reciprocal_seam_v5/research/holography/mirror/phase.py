"""Measure the relative two-occupation phase with only recorded arm preparations."""

import json
from fractions import Fraction as F
from itertools import product
from pathlib import Path

import numpy as np
from flint import acb, arb, ctx
from sympy import Matrix

from .... import dynamics as law
from . import decoder
from . import instrument as ins

HERE = Path(__file__).resolve().parent
# P opens at near, R at spare, V has no launch. All undergo both arm comparisons.
KEYS = "VPR"
# N = 2P-R and F = 2R-V as measurement contrasts at the cut.
N = (0, 2, -1)
FAR = (-1, 0, 2)
VAC = (1, 0, 0)
SAMPLES = 1 << 36
RADIUS = decoder.EPS
HELD = tuple(
    product(("P3", "P4", "P8", "R2", "R7"), ("R3", "R1", "P5", "P8", "P0"))
) + (
    ("R4", "V"),
    ("V", "R4"),
    ("P3", "V"),
    ("V", "P3"),
    ("P10", "P12"),
    ("P13", "R7"),
    ("R9", "R8"),
    ("R11", "P13"),
)


def opening(key):
    word = {"V": (0, 0, 0), "P": (4, 0, 0), "R": (0, 0, 4)}[key]
    runs = law.primary(word, ins.ARM, (0, 0))
    v = [0.0, 0.0, 0.0]
    for (w, link), p in law.distribution(runs).items():
        assert not any(link)
        v[0 if not w[0] and not w[1] else w.index(4) + 1] += p
    assert min(v) >= 0 and all(abs(4 * x - round(4 * x)) < 1e-11 for x in v)
    return [F(round(4 * x), 4) for x in v]


def all_primary():
    # Independent public primary launch contrasts at the two ends.
    z = np.array([opening(k) for k in KEYS], object)
    assert np.array_equal(np.array([VAC, N, FAR], object) @ z, np.eye(3))
    # This is a change of basis of observable comparisons, not a postselection.
    a = np.array([ins.preparation(k) for k in ("vac", "P0", "P1", "P2")], object)
    f = np.array(ins.preparation("F0"), object)
    r = (a[0] + f) / 2
    rows = np.vstack([a[:2], r, a[2:]])
    m = Matrix(rows.tolist())
    assert m.det() != 0
    return z, rows, str(m.det())


def probabilities():
    _, rows, _ = all_primary()
    data = np.kron(rows, rows)
    early = data @ ins.central()[:, :48]
    out = data @ np.column_stack(
        (np.kron(ins.arm(0), ins.arm(1)), ins.central()[:, 48:])
    )
    central = early.reshape(5, 5, 48)[:3, :3, 1]
    # Accessible tap columns for a release on a triple. The spare may be occupied
    # after the primary, so use all three sites, without tracing it out.
    controls = []
    for k in "PR":
        source = law.primary((4, 0, 0) if k == "P" else (0, 0, 4), ins.ARM, (0, 0))
        pulses = []
        for count, site in [(1, 1), (3, 0)]:
            banks = law.distribution(law.release(source, ins.ARM, count))
            p = sum(w for (labels, links), w in banks.items() if labels[site] == 4)
            assert abs(p * 256 - round(p * 256)) < 1e-10
            pulses.append(F(round(p * 256), 256))
        controls.append(pulses)
    return early, out, central, np.array(controls, object)


def coefficients(a, b, start):
    """Enumerate paths with a formal multiplier on each 11 contact."""
    v = {(start, 0): acb(1)}
    for i, j in ins.FIVE * 2:
        out = {}
        for (sites, power), z in v.items():
            if i in sites and j in sites:
                out[sites, power + 1] = out.get((sites, power + 1), 0) + z
            elif i in sites or j in sites:
                swap = tuple(j if k == i else i if k == j else k for k in sites)
                out[sites, power] = out.get((sites, power), 0) + a * z
                out[swap, power] = out.get((swap, power), 0) + b * z
            else:
                out[sites, power] = out.get((sites, power), 0) + z
        v = out
    assert max(p for (sites, p) in v if 2 in sites) <= 1
    base = arb(0)
    cross = acb(0)
    for i in (0, 1, 3, 4):
        final = tuple(sorted((2, i)))
        x, y = (v.get((final, k), acb(0)) for k in (0, 1))
        base += abs(x) ** 2 + abs(y) ** 2
        cross += x.conjugate() * y
    return base, 2 * cross.real, -2 * cross.imag


def enclosure(prob, p, h):
    def weighted(w, b):
        return sum(k * v for k, v in zip(w, b, strict=True))

    c = 1 - p
    re = (c * c + c * p * p - h) / (2 * c * p)
    # Select one of the conjugate orientations. A bipartite sign fixes the swap convention.
    a = acb(re, -(c - re * re).sqrt())
    b = acb(0, 1) * a * (p / c).sqrt()
    f = weighted(FAR, [weighted(FAR, row) for row in prob])
    n = weighted(N, [weighted(FAR, row) for row in prob])
    k, u, v = coefficients(a, b, (0, 4))
    l, w, q = coefficients(a, b, (1, 4))
    det = u * q - v * w
    assert not det.contains(0)
    x = ((f - k) * q - (n - l) * v) / det
    y = (u * (n - l) - w * (f - k)) / det
    z = acb(x, y)
    chi = z / (a * a - b * b)
    assert chi.imag > 0
    return {
        "exchange_probability": p,
        "survival_after_three": h,
        "one_stay": a,
        "one_swap": b,
        "FF": f,
        "NF": n,
        "two": z,
        "relative": chi,
        "positive_argument": chi.arg(),
        "deviation_from_quarter": abs(chi.arg() - arb.pi() / 2),
    }


def infer(sample_counts):
    with ctx.workprec(160):
        err = arb(RADIUS.numerator) / RADIUS.denominator

        def ball(t):
            return arb(int(t)) / SAMPLES + arb(0, err)

        q = np.array([ball(z) for z in sample_counts], dtype=object)

        # Partition the interval of each measured contrast before propagating it.
        # Each p or h comparison has error at most 3 eps since N = 2 P - R.
        def pieces(first, second):
            midpoint = arb(int(2 * first - second)) / SAMPLES
            return [midpoint + 3 * err * arb(i, 1) / 32 for i in range(-31, 32, 2)]

        p, h = [
            pieces(*col)
            for col in np.array(sample_counts[9:], dtype=object).reshape(2, 2).T
        ]
        limit = arb(1) / 100
        for a, b in product(p, h):
            result = enclosure(q[:9].reshape(3, 3), a, b)
            assert result["deviation_from_quarter"] < limit
        return 0.01


def fresh(key):
    if key == "V":
        return np.array(ins.preparation("vac"), object)
    if key.startswith("P"):
        return np.array(ins.preparation(key), object)
    return (fresh_atom("F" + key[1:]) + fresh_atom("S" + key[1:])) / 2


def fresh_atom(key):
    return np.array(ins.preparation(key), object)


def followups(terminal=False):
    rows = np.array([np.kron(fresh(a), fresh(b)) for a, b in HELD], object)
    if terminal:
        return rows @ np.column_stack(
            (np.kron(ins.arm(0), ins.arm(1)), ins.central()[:, 48:])
        )
    return rows @ ins.central()[:, :48]


def train():
    rng = np.random.default_rng(2026121714)
    a, b, c, d = probabilities()
    assert np.array_equal(c, a[:, 1].reshape(5, 5)[:3, :3])

    def shots(bank):
        return rng.binomial(SAMPLES, bank.astype(float)).tolist()

    cal = shots(a)
    controls = [
        *np.array(cal, dtype=int)[:, 1].reshape(5, 5)[:3, :3].ravel().tolist(),
        *shots(d.ravel()),
    ]
    return {
        "shots": SAMPLES,
        "cal_in": cal,
        "cal_out": shots(b),
        "test_in": shots(followups()),
        "thirteen": controls,
    }


def signature():
    from ..receivers.stream import digest

    return {
        name: digest(HERE / name)
        for name in (
            "phase.py",
            "decoder.py",
            "instrument.py",
            "primary_train.json",
            "primary_forecast.json",
        )
    }


def run(stage):
    if stage == "train":
        data = train()
        return [("primary_train", data), ("primary_forecast", decoder.fit(data))]
    if stage == "seal":
        return [("primary_freeze", signature())]
    if stage == "held":
        assert signature() == json.loads((HERE / "primary_freeze.json").read_text())
        rng = np.random.default_rng(2026121715)
        return [
            (
                "primary_held",
                {
                    "shots": SAMPLES,
                    "test_out": rng.binomial(
                        SAMPLES, followups(True).astype(float)
                    ).tolist(),
                },
            )
        ]
    raise ValueError(stage)


if __name__ == "__main__":
    import sys

    for name, receipt in run(sys.argv[1]):
        with (HERE / f"{name}.json").open("x") as f:
            f.write(json.dumps(receipt, separators=(",", ":")) + "\n")
        print(name)
