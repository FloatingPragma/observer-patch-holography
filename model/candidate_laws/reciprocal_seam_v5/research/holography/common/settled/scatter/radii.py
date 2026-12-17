"""Matched visit counts with different radii on the three-alternative modular reader."""

import json
from math import log, sqrt

import numpy as np

from . import delivery, echo, path, phase
from . import shells as s

CODES = {
    "centre": (1286, 0, 2, 3),
    "plus": (1286, 2, 3, 0),
    "minus": (2, 3, 0, 1286),
}
WORDS = {name: phase.word(seq) for name, seq in CODES.items()}

# Four visits on link 3 implement the identity up to a common electric phase.
# Alternative placements of the central visit in the routed transpositions
# balance the exchange price on the D, B and blank inputs separately.
ROUTES = {
    "centre": (
        "4466",
        "1121100100",
        "11226656622115522110112255",
        "4434433233",
        "3333",
    ),
    "plus": ("4466", "55221101122551122665662211", "3323344344", "0010011211", "3333"),
    "minus": ("55221101122551122665662211", "4434433233", "1121100100", "3333", "4466"),
}
BALANCED = {name: tuple(int(k) for k in "".join(seq)) for name, seq in ROUTES.items()}

VECTORS = {"centre": (0, 0, 0), "plus": (0.5, 0.5, 0), "minus": (-0.5, -0.5, 0)}
N = 1 << 23
SEED = 202612171558
EPS = sqrt(log(2 * 100 / 1e-6) / (2 * N))


def register(name):
    code = echo.basis(echo.COMPLEMENT)
    seq = BALANCED[name]
    brief = WORDS[name]
    assert len(seq) == 54 and len(brief) == 50
    delivery.close(np.bincount(seq), [5, 13, 10, 9, 6, 5, 6])
    delivery.close(np.bincount(brief), [8, 13, 13, 5, 3, 5, 3])
    delivery.close(echo.strip(seq), echo.strip(brief))
    initial = np.eye(4, dtype=complex)[:2]
    for symbol in CODES[name]:
        s.step(initial, np.array([symbol, symbol]))
    delivery.close(s.angular(initial), np.asarray(VECTORS[name]))
    delivery.close(echo.strip(seq) @ code[:, :2], path.BASIS @ initial.T)

    transport, at = echo.budget(echo.packed(seq), code)
    fast, _ = echo.budget(echo.packed(brief), code)
    delivery.close(np.diag(transport), [17, 17, 5])
    interval, final = echo.budget([echo.LEFT, echo.RIGHT], at)
    delivery.close(interval, 2 * echo.ACTIVE)
    delivery.close(final, at @ np.diag([-1j, -1j, 1]))
    return final, {
        "codes": list(CODES[name]),
        "short_visits": list(brief),
        "balanced_visits": list(seq),
        "short_transport_in_k": np.diag(fast).real.tolist(),
        "balanced_transport_in_k": np.diag(transport).real.tolist(),
        "balanced_DB_offdiagonal_in_k": [
            float(transport[0, 1].real),
            float(transport[0, 1].imag),
        ],
        "interval_in_k": np.diag(interval).real.tolist(),
    }


def selected(v):
    # Collapse only the physical terminal question, never the intermediate path.
    rows = (
        np.array(
            [[np.vdot(v, a @ v).real for a in delivery.branches(j)] for j in range(4)]
        )
        / 4
    )
    elsewhere, even, odd = rows.sum(axis=0)
    delivery.close(elsewhere, 0.75)
    delivery.close(even + odd, 0.25)
    return np.clip([elsewhere, even, rows[:2, 2].sum(), rows[2:, 2].sum()], 0, 1)


def sample(rng, v, expected):
    paid = selected(v)
    active = int(expected is not None)
    delivery.close(paid[2:].sum(), active / 4)
    prices = rng.multinomial(N, paid)
    odd = prices[2:].sum()
    assert abs(odd / N - active / 4) <= EPS
    ans = {"price": prices.tolist(), "action_in_k": 8 * odd / N}
    if not active:
        return ans
    signs, holds = [], []
    for a, target in zip("XYZ", expected, strict=True):
        out = phase.raw(path.analyze(a)) @ v
        prob = (abs(out[:4]) ** 2).sum()
        delivery.close(2 * prob - 1, target)
        signs.append(int(rng.binomial(N, prob)))
        p = selected(out)
        delivery.close(p[2], prob / 4)
        counts = rng.multinomial(N, p)
        holds.append(counts.tolist())
        forecast = signs[-1] / N * odd / N
        assert abs(forecast - counts[2] / N) < 3 * EPS
    u = np.array(signs) * 2 / N - 1
    assert np.max(abs(u - expected)) <= 2 * EPS
    r = float(np.linalg.norm(u))
    ans.update(
        {
            "plus_xyz": signs,
            "held_xyz": holds,
            "means": u.tolist(),
            "radius": r,
            "radius_interval": [max(0.0, r - 2 * sqrt(3) * EPS), r + 2 * sqrt(3) * EPS],
        }
    )
    return ans


def run():
    reg = delivery.check()
    rng = np.random.default_rng(SEED)
    reports = {}
    for name in CODES:
        final, row = register(name)
        row["vector"] = list(VECTORS[name])
        row["labels"] = {
            key: sample(rng, final[:, j], VECTORS[name] if j < 2 else None)
            for j, key in enumerate(("D", "B", "blank"))
        }
        reports[name] = row
    pooled = {}
    for label in ("D", "B"):
        sub = {name: row["labels"][label] for name, row in reports.items()}
        u = np.mean([sub[name]["means"] for name in ("plus", "minus")], axis=0)
        pooled[label] = u.tolist()
        assert abs(u).max() <= 2 * EPS
        assert sub["centre"]["radius_interval"][1] < 0.01
        for name in ("plus", "minus"):
            lo, hi = sub[name]["radius_interval"]
            assert 0.4 < lo < hi < 0.74
    # Independent fixed-size banks, with pre-launch retries only.
    total = N * 3 * (2 * 7 + 1)
    return {
        "manifest": reg["manifest"],
        "extract": reg["extract"],
        "seed": SEED,
        "shots_per_bank": N,
        "epsilon": EPS,
        "preparations": total,
        "X_launch_misses": int(rng.negative_binomial(total, 0.5)),
        "stock_misses": [
            int(rng.negative_binomial(total, min(1.0, row[-1])))
            for row in path.hardware()[2]
        ],
        "programs": reports,
        "pooled_plus_minus": pooled,
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
