"""Identify an individual noncoplanar visit from a terminal radiation record."""

import json
from math import log, sqrt

import numpy as np

from . import field_positions as f
from .registration import HERE, digest


def possible():
    # Kinematic support from registered local order, allowing a stay
    # or a swap at each active contact. No amplitudes in this step.
    T = np.eye(5, dtype=int)
    for layer in [[1], [0, 2], [3]]:
        for i in layer:
            T[[i, i + 1]] = T[[i + 1, i]] | T[[i, i + 1]]
    T = T.T
    paths = [[1], [2]]
    for _ in range(3):
        paths = [p + [int(j)] for p in paths for j in np.where(T[p[-1]])[0]]
    S = np.array([[0, 0, 0], [1, 0, 0], [1, 1, 0], [1, 2, 0], [1, 2, 1]])
    out = []
    for row in paths:
        a, b, c = np.diff(S[row], axis=0)
        if a @ np.cross(b, c):
            out.append("".join("ABCDE"[j] for j in row))
    assert out == ["CABE"] and np.flatnonzero(T[0] * T[:, 4]).tolist() == [1]
    return {"support": T.tolist(), "possible": len(paths), "rank_three": out}


def decode(signs, home, receipt, end=4):
    idx = f.ROLES.index(home) + 1
    den = receipt["bins"]
    assert den == signs["bins"]
    level, _ = f.predict(signs["panels"][home], den, np.array(signs["baseline"]))
    out = {}
    for name, samples in receipt["arms"].items():
        chosen = int(name[0]) - 4
        hist = {}
        for row in samples:
            y = f.invert([(row[idx], row[-1])], level, den)
            vector = hist.setdefault(row[0], np.zeros(20, dtype=int))
            vector += y
        assert sum(x.sum() for x in hist.values()) == receipt["trials"]
        target = f.PAIRS[:, chosen] == end
        seq = f.PAIRS[target, 1 - chosen].argsort()
        out[name] = {s: v[target][seq] for s, v in hist.items()}
    return out


def stats(q, tag, n, e):
    start, split, third = [q[str(tag) + "_" + s] for s in ("C", "CA", "CAB")]
    free = start["1"] / n
    marked = (split["10"] + split["11"]) / n
    cab = third["111"] / n
    assert third.get("110", np.zeros(4)).sum() == 0
    # The interference lower bound spends no affirmative A or B counts.
    # Keep the two-sided allowance on each of the four other-mark bins.
    diff = np.maximum(0, abs(marked - free) - 2 * e)
    lower = diff**2 / (4 * (marked + e))
    yes = split["11"] / n
    assert lower.sum() < yes.sum() - e
    assert abs(cab.sum() - yes.sum()) < 2 * e
    assert marked.sum() - free.sum() > 2 * e
    return {
        "C_E": float(free.sum()),
        "C_unread_A_E": float(marked.sum()),
        "C_A_E": float(yes.sum()),
        "C_A_B_E": float(cab.sum()),
        "C_A_no_B_E": 0,
        "contrast_lower": float(marked.sum() - free.sum() - 2 * e),
        "other_at_ABCD": [
            {"free": float(x), "marked": float(y), "lower": float(w)}
            for x, y, w in zip(free, marked, lower, strict=True)
        ],
        "indirect_lower": float(lower.sum()),
        "direct_interval": [float(cab.sum() - e), float(cab.sum() + e)],
    }


def make():
    src = HERE / "strand_cross.json"
    data = json.loads(src.read_bytes())
    pilots = json.loads((HERE / "strand_signs.json").read_bytes())
    ruler = json.loads((HERE / "field_positions.json").read_bytes())
    assert data["source"] == ruler["guide"]
    assert data["chart"] == pilots["chart"] == digest(HERE / "strand_chart.json")
    assert ruler["inputs"]["strand_signs.json"] == digest(HERE / "strand_signs.json")
    p, q = [decode(pilots, h, data) for h in f.ROLES]
    for arm, items in p.items():
        for key, v in items.items():
            np.testing.assert_array_equal(v, q[arm][key])
    # Same terminal releases read on distinct exterior seams.
    N = data["trials"]
    e = sqrt(log(2 * 24 / 0.001) / (2 * N)) + 1e-10
    k = possible()
    times = np.array(ruler["matching"]["times"])
    gaps = times[1:] - times[:-1, ::-1]
    motion = {}
    for name, panel in ruler["panels"].items():
        xyz = np.array(panel["positions"])[[2, 0, 1, 4]]
        rows = np.diff(xyz, axis=0)
        det = abs(np.linalg.det(rows))
        assert abs(det**2 - 2.5) < 1e-12
        motion[name] = {
            "positions": xyz.tolist(),
            "velocity_at_midpoints": (rows / gaps.mean(1)[:, None]).tolist(),
            "speed_bounds": (
                np.linalg.norm(rows, axis=-1)[:, None] / gaps[:, ::-1]
            ).tolist(),
            "tetrahedron_volume": float(det / 6),
            "absolute_velocity_determinant_bounds": (
                det / gaps.prod(axis=0)[::-1]
            ).tolist(),
        }
    U = np.asarray(ruler["matching"]["orthogonal"])
    np.testing.assert_allclose(
        np.array(motion["P"]["velocity_at_midpoints"]) @ U,
        motion["Q"]["velocity_at_midpoints"],
        atol=1e-12,
        rtol=0,
    )
    return {
        "source": ruler["source"],
        "guide": data["source"],
        "inputs": {
            n: digest(HERE / n)
            for n in ["strand_cross.json", "strand_signs.json", "field_positions.json"]
        },
        "scope": "2a to 2b. One tagged mark, three monitor settings. Both exterior readers see the same shots. The marked and unmarked laws differ. Phase intervals use matched replicas.",
        **k,
        "shots": N,
        "failure": 0.001,
        "allowance": e,
        "tags": {str(t): stats(p, t, N, e) for t in (4, 5)},
        "times": times.tolist(),
        "motion": motion,
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=1, allow_nan=False))
