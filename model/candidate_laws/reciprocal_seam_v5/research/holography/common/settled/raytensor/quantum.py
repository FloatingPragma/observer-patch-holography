"""Blind disclosure from high-bit pilots, including an adaptive sharp-axis reader."""

import argparse
import json
from fractions import Fraction as F
from functools import cache
from math import ceil, lcm, sqrt
from pathlib import Path

import numpy as np
from flint import arb, ctx
from sympy import Matrix

from ..scatter import path, phase
from . import aperture, experiment, pairs, panel

HERE = Path(__file__).parent
SEED = 202612171431
XYZ = np.rint(16 * aperture.NODES).astype(np.int64)
GROUP = aperture.ORBIT
MASS = aperture.EXACT
Z = [F(sum(i * i for i in v), 256) for v in panel.REPS]
WEIGHTS = [MASS[i] / int(np.sum(GROUP == i)) for i in GROUP]
SCORE = [w * (F(1, 6) - Z[i] / 3) for w, i in zip(WEIGHTS, GROUP, strict=True)]


def integers(values):
    d = lcm(*(x.denominator for x in values))
    return d, [int(d * x) for x in values]


def spectrum(copies, price=F(0)):
    """Exact eigenvalues of the signed high-bit experiment minus a disclosure tax."""
    den, coeff = integers([y - price * w for y, w in zip(SCORE, WEIGHTS, strict=True)])
    assert sum(map(abs, coeff)) * 32**copies < 2**62
    total = np.zeros((2**copies, 2**copies, 2), dtype=np.int64)
    for (x, y, z), a in zip(XYZ, coeff, strict=True):
        real = np.array([[16 + z, x], [x, 16 - z]])
        imag = np.array([[0, -y], [y, 0]])
        r, j = np.ones((1, 1), dtype=np.int64), np.zeros((1, 1), dtype=np.int64)
        for _ in range(copies):
            r, j = (
                np.kron(r, real) - np.kron(j, imag),
                np.kron(r, imag) + np.kron(j, real),
            )
        total[:, :, 0] += a * r
        total[:, :, 1] += a * j
    assert not total[:, :, 1].any()
    matrix = Matrix(total[:, :, 0])
    assert matrix.is_symmetric()
    scale = den * 32**copies
    ev = matrix.eigenvals()
    assert all(v.is_Integer for v in ev)
    return {F(int(v), scale): int(n) for v, n in sorted(ev.items())}


def positive(spectrum):
    return sum(x * n for x, n in spectrum.items() if x > 0)


def sharp(copies):
    """Maximize the reward over all adaptive trees of X/Y/Z terminal signs."""
    assert 0 < copies <= 9
    den, coeff = integers(SCORE)
    coeff = np.array(coeff, dtype=object)
    factors = np.stack([16 + XYZ, 16 - XYZ], axis=2).reshape(57, 6)

    def value(column):
        return coeff @ column.astype(object)

    zero = np.zeros(57, dtype=np.int64)

    @cache
    def solve(history):
        if sum(history) == copies:
            # The actual sign words, with common denominator 32**copies.
            likelihood = np.prod(factors ** np.array(history), axis=1)
            return likelihood if value(likelihood) > 0 else zero

        def child(i):
            return solve(history[:i] + (history[i] + 1,) + history[i + 1 :])

        # Prefix likelihood is included on every branch. First maximizing axis wins.
        return max((child(i) + child(i + 1) for i in (0, 2, 4)), key=value)

    wins = solve((0,) * 6)
    solve.cache_clear()
    # Randomly rotate the three queries before starting, giving constant rates on orbits.
    return F(value(wins), den * 32**copies), [
        F(int(wins[GROUP == i].sum()), int(np.sum(GROUP == i)) * 32**copies)
        for i in range(4)
    ]


def native_pilots():
    """Run the physical turns and the same fixed high-bit questions at every site."""
    seed = path.prepare()
    rotate = [
        phase.raw(path.move(0, 2) + path.move(1, 3)),
        phase.raw(path.phase(2) + path.phase(3)),
    ]
    ask = [phase.raw(path.analyze(axis)) for axis in "XYZ"]
    sizes = []
    for i, seq in enumerate(panel.CODES):
        todo = [phase.raw(phase.word(seq)) @ seed]
        seen = set()
        while todo:
            state = todo.pop()
            v = np.array(
                [16 * (2 * np.sum(abs((a @ state)[:4]) ** 2) - 1) for a in ask]
            )
            np.testing.assert_allclose(v, np.rint(v), atol=2e-10, rtol=0)
            key = tuple(np.rint(v).astype(int))
            if key in seen:
                continue
            seen.add(key)
            todo.extend(turn @ state for turn in rotate)
        assert seen == set(map(tuple, XYZ[GROUP == i]))
        sizes.append(len(seen))
    return sizes


def moments(gate):
    return sum(MASS * gate), sum(MASS * gate * Z)


def ball(q):
    return arb(q.numerator) / q.denominator


def rules():
    three = spectrum(3)
    four = spectrum(4)
    five = spectrum(5, F(1, 16))
    unsym = [(11 - 10 * z - z * z) / 16 for z in Z]
    a, b = moments(unsym)
    assert positive(four) == a / 6 - b / 3
    eight, _ = sharp(8)
    nine, raw = sharp(9)
    a, b = moments(raw)
    assert nine == a / 6 - b / 3
    # m=6 total spin zero and one, including their multiplicities.
    singlet = [5 * (1 - z) ** 3 / 64 for z in Z]
    triplet = [9 * (1 - z) ** 2 * (3 + z) / 64 for z in Z]
    a, b = map(ball, moments(singlet))
    c, d = map(ball, moments(triplet))
    m0, m1 = aperture.moments(arb(3) / 4)
    target = 9 * arb(7).sqrt() / (640 * arb.pi())
    assert (m0 / 6 - m1 / 3 - target).contains(0)
    upper = m0 / 16 + ball(positive(five))
    assert ball(positive(three)) < target < ball(positive(four))
    assert ball(eight) < target < ball(nine) and upper < target
    p, q = (d * m0 - c * m1) / (a * d - b * c), (a * m1 - b * m0) / (a * d - b * c)
    assert 0 < p < 1 and 0 < q < 1
    gates = {
        "collective_4": [ball(x) * target / ball(positive(four)) for x in unsym],
        "moments_6": [
            p * ball(x) + q * ball(y) for x, y in zip(singlet, triplet, strict=True)
        ],
        "sharp_9": [ball(x) * target / ball(nine) for x in raw],
    }
    for gate in gates.values():
        assert all(0 < g < 1 for g in gate)
    return {
        "target": float(target),
        "M0": float(m0),
        "M1": float(m1),
        "spectra": {
            name: {str(v): n for v, n in spec.items()}
            for name, spec in (("3", three), ("4", four), ("5_minus_1_over_16", five))
        },
        "optimal_gain": {
            "three": str(positive(three)),
            "four": str(positive(four)),
            "sharp8": str(eight),
            "sharp9": str(nine),
        },
        "upper_at_M0_five": float(upper),
        "spin01": [float(p), float(q)],
        "retention4": float(target / ball(positive(four))),
        "retention9": float(target / ball(nine)),
        "raw_sharp9": list(map(str, raw)),
        "gates": {name: list(map(float, g)) for name, g in gates.items()},
    }


def journal(rng, f, mixed, gate, shuffle):
    """Marginalize the hidden settings before drawing the public reports."""
    _, table = pairs.latent(f, mixed)
    # Fair terminal labels on each activation. The intervention pairing is private.
    p = np.asarray(gate)[GROUP]
    visible = aperture.WEIGHTS @ p
    if shuffle:
        p = np.full_like(p, visible)
    a, b, c = p @ np.array(table, float)
    probs = np.array([a / 2, b / 2, c / 2, a / 2, b / 2, c / 2, c, 1 - visible])
    assert min(probs) > 0 and abs(sum(probs) - 1) < 1e-14
    d = float(f.gain)
    n = ceil(F(2**35, 1) / f.gain**2)
    draws = rng.multinomial(n, probs)
    labels = pairs.public(draws[:7][None, :])[:, 0, :]
    public = np.column_stack([labels, np.repeat(draws[-1], 2)])
    assert (public.sum(1) == n).all()
    # H uses only the counts of D and B on each side, including waits in n.
    gain = 18 / (d * d * panel.AREA)
    estimate = gain * (public[0, :2].sum() - public[1, :2].sum()) / n
    passed, signs = panel.observe(f, mixed)
    predicted = 0 if shuffle else (signs @ signs) / (d * d)
    assert abs((a - b) * gain - predicted) < 1e-10
    width = gain * (passed * sqrt(52 * visible / n) + 4 * 26 / (3 * n))
    assert abs(estimate - predicted) < width
    return {
        "offers": n,
        "public": public.tolist(),
        "estimate": estimate,
        "width": width,
        "predicted": predicted,
    }


def run():
    with ctx.workprec(128):
        info = rules()
    reg = panel.sky.registration()
    f = panel.settings()[-1]
    result = {
        "seed": SEED,
        "manifest": reg["manifest"],
        "extract": reg["extract"],
        "native_orbit_sizes": native_pilots(),
        "normal": list(map(str, f.normal)),
        "gain": str(f.gain),
        "rules": info,
    }
    rng = np.random.default_rng(SEED)
    for name, gate in info["gates"].items():
        result[name] = {
            key: journal(rng, f, mixed, gate, shuffle)
            for key, mixed, shuffle in (
                ("ray", False, False),
                ("mixture", True, False),
                ("shuffle", False, True),
            )
        }
    return experiment.rounded(result)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    data = run()
    receipt = HERE / "quantum.json"
    if parser.parse_args().write:
        receipt.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")
    else:
        experiment.replay(data, json.loads(receipt.read_text()))
    print(data["rules"])
    for name in data["rules"]["gates"]:
        print(name, [(row["estimate"], row["width"]) for row in data[name].values()])
