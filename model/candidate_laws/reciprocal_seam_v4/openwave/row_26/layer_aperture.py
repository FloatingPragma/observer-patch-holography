"""How the parity of a source controls the projection between two rulers."""

import json
from math import sqrt
from pathlib import Path

import numpy as np

from . import (
    layer_current as lc,
    crossing_bit,
    moving_ceiling as mc,
    live_partitions as lp,
)
from ..row_27 import guide_scale

OUT = Path(__file__).with_suffix(".json")
SIGN = np.array([1, -1] * 3)
OPPOSITE = (1 - np.outer(SIGN, SIGN)) // 2
SCALE = 2 * (1 + 1 / sqrt(5)) / 3


def ranges(g):
    # Only the response blocks select the displacements.
    taps = {(i, j): np.array(x).reshape(3, 3) for i, j, *x in g["taps"]}
    counts, _, _ = guide_scale.recover(g["owners"], taps)
    assert np.array_equal(counts.sum(axis=1), (1 - SIGN) // 2)
    d = counts[:, None, :] - counts[None, :, :]
    # Integer coefficients for either equiangular calibration.
    diag = (d * d).sum(axis=2)
    off = d.sum(axis=2) ** 2 - diag
    assert np.array_equal(diag + off, OPPOSITE)
    p = diag - off / 2
    for ij, val in g["squares"].items():
        i, j = (int(c) - 1 for c in ij)
        assert p[i, j] == val
    r = diag - off / sqrt(5)
    np.testing.assert_allclose(
        r, SCALE * p + (1 - SCALE) * OPPOSITE, rtol=0, atol=1e-13
    )
    return p, r


def steady():
    # At B the sum over signed sites equals the sum of idle currents.
    q, j, _ = lc.stress.frame(1)
    assert np.array_equal(np.einsum("k,kij->ij", SIGN, q), j.sum(axis=0))
    # In any stationary difference all currents vanish. Check via prefix sums.
    gate = lc.n.B
    _, j1, _ = lc.stress.frame(0)
    q2 = lc.n.pull(lc.n.F, q)
    both = j + lc.n.pull(gate, j1)
    assert np.array_equal(np.cumsum(q - q2, axis=0)[:-1], both)
    assert not j[1::2].any() and not j1[::2].any()
    src = crossing_bit.launch_directions()
    profiles = np.array([np.einsum("kij,ji->k", q, src[k]).real for k in ("F", "R")])
    np.testing.assert_allclose(
        profiles, [[0, 0, 1, 1, 0, 0], [0, 0.5, 0.5, 0.5, 0.5, 0]], rtol=0, atol=1e-12
    )
    return profiles


def comparisons(arms, change, dist):
    # A common additive t*Q is immaterial to spatial differences.
    f, r = -arms @ dist.T
    x, y = f[2] - f[1], r[2] - r[1]
    assert x > 0
    m = -change @ dist.T
    assert np.array_equal(change.sum(axis=1), [0, 0, 0])
    left, right = m[:, 2], m[:, 3]
    assert np.max(abs(left + right)) < 1e-12
    assert abs(left[0] + left[1]) < 1e-12 and left[0] == 1
    assert abs(m[0, 1] + left[2]) < 1e-12
    return dict(
        steady_shifts=[x, y],
        R_over_F=y / x,
        centre_3=left.tolist(),
        centre_4=right.tolist(),
        moving_ratio=-left[2] / left[0],
    )


def pressure_trial():
    # Two trace-zero directions of equal calibrated amplitude at the blank.
    d = 2 * (lc.prepare(1) - lc.prepare(-1))
    z = (mc.cross(8, 9) - mc.cross(3, 6)) / 2
    effects = list(lc.n.basis([0, 1, 4, 5]))
    probes = {}
    for name, initial in [("D", d), ("Z", z)]:
        x = initial
        for direction in (-1, 1):
            assert np.linalg.eigvalsh(lc.n.ID / 20 + direction * x / 40).min() > 0
        panels = []
        for i, g in enumerate((lc.n.B, lc.n.A, lc.n.B)):
            assert not any(np.vdot(m, x) for m in effects)
            read = lc.read(x, i)
            assert sum(read["q"]) == sum(read["pressure"]) == 0
            assert np.array_equal(
                read["pressure"], read["q"] if name == "D" or i == 2 else np.zeros(6)
            )
            panels.append(read)
            x = g @ x @ g.conj().T
        panels.append(lc.read(x, 3))
        probes[name] = panels
    assert all(x["q"] == [0, 1, 1, -1, -1, 0] for x in probes["Z"][:3])
    for kind in ("q", "current", "pressure"):
        assert np.array_equal(
            np.array(probes["D"][0][kind]) - probes["D"][2][kind], probes["Z"][2][kind]
        )
    for name, sgn in (("D", -1), ("Z", 1)):
        assert [r["odd"][1] for r in probes[name]] == (
            [0] * 4 if name == "D" else [1, 1, 0, 0]
        )
        assert all(r["odd"][3] == -r["odd"][1] for r in probes[name])
        last = probes[name][-1]
        assert np.array_equal(
            np.subtract(last["q"], last["pressure"]),
            sgn * np.array([0.5, 0.5, 0, 0, -0.5, -0.5]),
        )
    return probes


def closure():
    d = 2 * (lc.prepare(1) - lc.prepare(-1))
    z = (mc.cross(8, 9) - mc.cross(3, 6)) / 2
    rev = lc.n.ID[[lc.n.WORDS.index(w[::-1]) for w in lc.n.WORDS]]
    questions = lp.live.questions()

    def rates(x):
        return 32 * np.einsum("kij,ji->k", questions, x)

    a = lc.n.F
    residual = a @ (z + d) @ a.conj().T - d
    for v in (d, residual):
        assert np.array_equal(rates(v), -rates(rev @ v @ rev))
    assert np.array_equal(rates(d), [16, -16, 0, 0, 0, 0, 0, 0])
    assert np.array_equal(rates(residual), [-12, 12, -4, 4, 0, 0, 0, 0])
    count = active = 0
    for group in lp.partitions(8):
        m = [0] * 8
        for block in group:
            mass = sum(lp.live.BLANK[i] for i in block)
            for i in block:
                m[i] = mass
        count += 1
        if m[0] != m[1]:
            active += 1
            assert m[0] ** 3 * m[2] != m[1] ** 3 * m[3]
    assert (count, active) == (4140, 3138)
    return dict(
        tested=count,
        nonzero_at_release=active,
        mismatch_times_32=rates(residual).real.astype(int).tolist(),
    )


def report():
    data = json.loads(guide_scale.OUT.read_text())
    run = lc.report()
    assert data["manifest"] == run["manifest"]
    arms = steady()
    change = 2 * np.array([s["change"]["q"] for s in run["stops"][:3]])
    assert np.array_equal(change @ SIGN, [2, -2, 2])
    surveys = {}
    for entry in run["entries"]:
        levels = [comparisons(arms, change, d) for d in ranges(data["entries"][entry])]
        expected = 0.5 if entry == "1235" else 1.0
        assert all(abs(s["R_over_F"] - expected) < 1e-12 for s in levels)
        assert levels[0]["moving_ratio"] == 2
        assert abs(levels[1]["moving_ratio"] - (3 * SCALE - 1)) < 1e-12
        surveys[entry] = dict(plane=levels[0], colour=levels[1])
    gain = 3 * SCALE - 1
    return dict(
        manifest=run["manifest"],
        scale=SCALE,
        per_unit_change=change.tolist(),
        pressure_controls=pressure_trial(),
        sign_test=closure(),
        readings=surveys,
        threshold_over_error=4 * (4 + gain) / (2 - gain),
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
