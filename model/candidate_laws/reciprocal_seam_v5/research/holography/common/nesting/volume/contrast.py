"""Compare a change in field correlations with a change invisible to all fields."""

import json
from fractions import Fraction as F
from math import sqrt

import numpy as np
from flint import ctx

from ..propagation import balls
from . import mix, read

SHOTS = 2**42
SEED = 202612171018
STEPS = (-mix.STEP, F(0), mix.STEP)
REPEATS = (3, 13)


def arms(reg, words, rows):
    selected = [i for i, f in enumerate(words) if f[4] == 3]
    base = {i: sum(z for _, _, z in rows[i]) for i in selected}
    overall = sum(base.values())
    assert overall == 4096
    by_target = {}
    for arm in ("cross", "fixed"):
        cell = []
        for i in selected:
            for row, _, m in rows[i]:
                p = F(m, overall)
                if arm == "cross":
                    d = F(m * mix.SHIFT.get(i, 0), base[i])
                elif i == 346:
                    [s] = read.compare.sharp.single(row)
                    d = F(m * 4, base[i]) * F({7: 1, 11: 1, 9: -2, 10: 0}[s], 12)
                else:
                    d = F(0)
                assert p > abs(d * mix.STEP)
                cell.append((words[i], row, p, d))
        by_target[arm] = cell
    A, B = by_target.values()
    # Every possible release using only the signed field has the original distribution on B.
    assert not mix.change(B, lambda f, _r: f)[1]
    assert len(mix.change(A, lambda f, _r: f)[1]) == 4
    for k in (7, 11):

        def local(f, r, k=k):
            return mix.symbol(k, f, r)

        assert mix.change(A, local) == mix.change(B, local)

    def together(f, r):
        return mix.symbol(7, f, r), mix.symbol(11, f, r)

    assert mix.change(A, together) != mix.change(B, together)

    def interior(f, r):
        return read.compare.read(reg, f, r, [790, 1113], "joint")

    assert mix.change(A, interior) == mix.change(B, interior)
    p, d = mix.change(B, interior)
    assert mix.exact_slope(p, d) == "3/2"
    return {i: F(z, overall) for i, z in base.items()}, p, d


def forecast():
    reg, words, rows, digests = read.compare.sharp.replay()
    base, p, d = arms(reg, words, rows)
    rng = np.random.default_rng(SEED)
    net = balls.response.tree(reg)
    c = 1118
    plan = balls.response.topology(net, c)
    out = {}
    with ctx.workprec(192):
        gain = mix.entropy(p, d, mix.STEP) - mix.entropy(p, d, F(0))
        hit = mix.meter()["active_transfer"]
        # Approximate a real detector with independent binomial samples. The
        # probabilities are evaluated on the law. The RNG is a shot control.
        shots = []
        err = sqrt(13 / SHOTS) + 1e-11
        for t in STEPS:
            q = (0.25 + float(t) / 12) * hit
            for name in ("cross", "fixed"):
                z = int(rng.binomial(SHOTS, q))
                assert abs(z / SHOTS - q) <= err
                shots.append([name, str(t), z])
        for j in (4, 0):
            right = reg["sites"].index(c)
            records = []
            table = {i: balls.registered(net, c, j, words[i])[:13, right] for i in base}
            deriv = sum(float(delta) * table[i] for i, delta in mix.SHIFT.items())
            prob = sum(float(weight) * table[i] for i, weight in base.items())
            arb_delta = [
                list(balls.positions(plan, j, words[i]))[:13] for i in mix.SHIFT
            ]
            for n in range(13):
                contrast = sum(
                    z[n][right] * m
                    for z, m in zip(arb_delta, mix.SHIFT.values(), strict=True)
                )
                assert abs(contrast - deriv[n]) < 1e-12
                if j == 0 or n < 2:
                    assert contrast.contains(0)
                if j == 4 and n in (2, 12):
                    assert abs(contrast) > 1e-6
            for n in REPEATS:
                counts = []
                for t in STEPS:
                    for name, z in (("cross", float(t)), ("fixed", 0)):
                        q = prob[n - 1] + z * deriv[n - 1]
                        y = int(rng.binomial(SHOTS, q))
                        assert abs(y / SHOTS - q) <= err
                        counts.append([name, str(t), y])
                records.append(
                    {
                        "lists": n,
                        "visits": 3 * n,
                        "reference": float(prob[n - 1]),
                        "cross_slope": float(deriv[n - 1]),
                        "counts": counts,
                    }
                )
            out[str(j)] = records
    return {
        "manifest": digests["manifest.json"],
        "seed": SEED,
        "shots": SHOTS,
        "tolerance": err,
        "two_home_gain_at_positive_step": float(gain),
        "terminal_charge": shots,
        "observer_0": out,
    }


if __name__ == "__main__":
    results = forecast()
    (read.HERE / "contrast.json").write_text(json.dumps(results, indent=2) + "\n")
    print(results["observer_0"]["4"][-1])
