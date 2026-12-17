"""Static response to two signed biases, measured at the ends of a World line."""

import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from ... import dynamics as law
from ..world import stress
from . import cut_modes, strict_price

OUT = Path(__file__).with_suffix(".json")
A, B, C = cut_modes.LINE[:3]
SLOTS = (1, 0, 2)  # ascending owner order is B, A, C
LINKS = ((1, 0), (0, 2))
# Parent, child. Only AB and BC are released. All other contacts are held.
ARMS = (
    ((A, 1112), (A, 1114)),
    ((B, 790), (790, 796), (796, 785), (785, 787), (785, 1106)),
    ((C, 1119), (1119, 1117)),
)
MODES = ((1, 1), (-1, 1), (1, 0), (0, 1))
BASE = np.array([[-2, -2], [2, -2], [2, 2]])


def registration():
    survey = cut_modes.registration()
    names, _, rows = stress.panel()
    links = {frozenset(i - stress.BASE for i in r["owners"]) for r in rows}
    used = [A, B, C] + [i for branch in ARMS for _, i in branch]
    assert sorted((A, B, C)) == [B, A, C] and C == 1118
    assert len(set(used)) == len(used) and set(used) <= set(names)
    assert all(frozenset(edge) in links for branch in ARMS for edge in branch)
    assert survey["manifest"] == strict_price.PIN
    return {
        "manifest": survey["manifest"],
        "homes": [stress.BASE + i for i in (A, B, C)],
        "depths": survey["depths"][:2],
        "parked_suffixes": [[i for _, i in branch] for branch in ARMS],
    }


def prepare(h):
    x, y = h
    counts = (1 + x, 2 - x + y, 1 - y)
    parked = []
    for j, branch in enumerate(ARMS):
        labels = [5] * (j == 1) + [1] * counts[j]
        parked.append(labels + [4] * (len(branch) - len(labels)))
    assert sorted(i for arm in parked for i in arm) == [1] * 4 + [4] * 4 + [5]
    supplied = [sum(law.Q[i] for i in arm) for arm in parked]
    state = law.primary([5, 1, 1], LINKS, (2 + x, -2 + y))
    (((word, field, tape), value),) = state.items()
    assert word == (5, 1, 1) and value == 1
    assert all(r[2:4] == (1, 1) for r in tape)
    sector = law.Sector(LINKS, dict(enumerate(word)), field)
    assert sector.layers == ((0,), (1,))
    assert [-sector.exterior[i] for i in SLOTS] == supplied
    return state, parked


def window():
    weights = np.array([1.0])
    for _ in range(8):
        weights = np.convolve(weights, np.ones(16) / 16)
    return weights


def readings(h, delay=2):
    """Fresh preparations at every stop. No intermediate question."""
    state, parked = prepare(h)

    def shot(n):
        out = law.distribution(law.release(state, LINKS, 2 * n))
        p = np.zeros(2)
        for (w, field), prob in out.items():
            hits = np.array([w[1] == 5, w[2] == 5])
            assert field == (2 + h[0] - 4 * hits[0], -2 + h[1] + 4 * hits[1])
            p += hits * prob
        return p

    weights = window()
    return {
        "bias": h,
        "parked": parked,
        "first": shot(1).tolist(),
        "late": (
            weights @ np.array([shot(delay + n) for n in range(len(weights))])
        ).tolist(),
    }


def step(h, g, chi, *, active_only=False):
    """Predict in A,B,C order. Remove the position-independent phase."""
    u = np.eye(3)
    for j, d in enumerate(np.diff(np.eye(3), axis=0)):
        drive = h[j] * BASE[:, j] if active_only else BASE @ h
        u = expm(-1j * (g * np.outer(d, d) + 2 * chi * np.diag(drive))) @ u
    return u


def dc(u):
    """Infinite mean for a sharp launch at B, with distinct sweep phases."""
    z, v = np.linalg.eig(u)
    assert min(abs(z[i] - z[j]) for i in range(3) for j in range(i)) > 0.52
    return (abs(v[[0, 2]]) ** 2 @ abs(v[1]) ** 2).tolist()


def contrast(pair, key):
    pos, neg = pair
    return (pos["bias"] + np.array([-2, 2]) * np.subtract(pos[key], neg[key])).tolist()


def report():
    source = registration()
    cal = json.loads(strict_price.OUT.read_bytes())["calibration"]
    g, chi = strict_price.decode(cal["sharp"], cal["strict"])
    rows = []
    for h in MODES:
        pair = []
        for sign in (1, -1):
            bias = tuple(sign * x for x in h)
            data = readings(bias)
            data["prediction"] = dc(step(bias, g, chi))
            data["active_only"] = dc(step(bias, g, chi, active_only=True))
            pair.append(data)
        rows.append(
            {
                "rates": pair,
                "late": contrast(pair, "late"),
                "prediction": contrast(pair, "prediction"),
                "active_only": contrast(pair, "active_only"),
            }
        )
    low, high, remote, local = [r["late"][1] for r in rows]
    return {
        "registration": source,
        "calibration": [cal["sharp"], cal["strict"]],
        "modes": rows,
        "linear_prediction_C": [(low - high) / 2, (low + high) / 2],
        "mixed_coefficients_C": [(low - high) / 2 - remote, (low + high) / 2 - local],
        "separate_arms_residual_C": low - remote - local,
    }


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
