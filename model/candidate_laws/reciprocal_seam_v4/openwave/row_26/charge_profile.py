"""Recover a matched steady source at write six and its last correlation at seven."""

from functools import cache
import json
from pathlib import Path

import numpy as np

from . import crossing_bit as cb, probe_guide as guide, regional_null as rn

OUT = Path(__file__).with_suffix(".json")
READ = [0, 2, 6]  # 1, 3, X


@cache
def directions():
    launch = cb.launch_directions()
    v, u = rn.directions()
    cols = np.stack([launch["F"], launch["R"], v, u])
    obs = np.array(
        [np.einsum("kij,ji->k", cols, x).real for x in (cb.P[2], cb.P[1], cb.Q)]
    )
    np.testing.assert_allclose(
        obs, [[1, 0, 0, 0], [0, 0.5, 0, 0], [2, 2, 0, 0]], rtol=0, atol=2e-13
    )
    return cols


def stops(sheet):
    s, cal, start, loc = guide.open_guide(sheet, [3], [1])
    gates = guide.gates(s)
    x = start
    for i in range(7):
        x = guide.advance(gates[i % len(cal)], x)
        yield np.stack([guide.effect(x, mask) for mask in (loc == 1).T])


def responses(e):
    m = np.einsum("kij,aji->ka", e, directions()).real
    assert abs(m.sum(axis=0)).max() < 1e-12
    return m


def report():
    sheet = guide.registration()["1235"]
    effects = list(stops(sheet))
    changes = [responses(e) for e in effects]
    ranks = [int(np.linalg.matrix_rank(x, tol=1e-10)) for x in changes]
    assert ranks == [0, 0, 0, 1, 2, 3, 4]
    m = changes[5]
    assert np.max(abs(m[:, 3])) < 1e-13
    inv = np.linalg.inv(m[READ, :3])
    predictor = m[[1, 3], :3] @ inv
    seventh = changes[6][4]
    decoder = np.vstack([inv[0], inv[1] / 2, 2 * inv[:2].sum(axis=0)])
    # Keep the two signs and the independent total separate from the probe.
    arms = {}
    for key, delta in zip(("F", "R", "V0", "U"), directions(), strict=True):
        high, low = [
            cb.ID / 20 + sign * delta / (40 if key == "U" else 4096) for sign in [1, -1]
        ]
        assert min(np.linalg.eigvalsh(x).min() for x in (high, low)) > 0
        dp = high - low
        prob = [np.einsum("kij,ji->k", e, dp).real for e in effects]
        observed = prob[5][READ]
        direct = [float(np.vdot(op, dp).real) for op in (cb.P[2], cb.P[1], cb.Q)]
        np.testing.assert_allclose(decoder @ observed, direct, rtol=0, atol=5e-14)
        np.testing.assert_allclose(
            predictor @ observed, prob[5][[1, 3]], rtol=0, atol=5e-14
        )
        arms[key] = dict(
            six=prob[5].tolist(),
            seven=prob[6].tolist(),
            neutral=direct,
            fifth_at_seven_without_complement=float(seventh[:3] @ inv @ observed),
        )
    return dict(
        manifest=json.loads(guide.guide.OUT.read_text())["manifest"],
        names=[*sheet[0], sheet[1][3, 0][0]],
        ranks=ranks,
        directions=["F", "R", "V0", "U"],
        slopes=[x.tolist() for x in changes[3:]],
        weights_c_b_Q=decoder.tolist(),
        max_gain=np.abs(decoder).sum(axis=1).tolist(),
        held_2_4=predictor.tolist(),
        held_5_at_7=(seventh[:3] @ inv).tolist(),
        complement_slope=float(seventh[3]),
        arms=arms,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
