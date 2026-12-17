"""Local neutral appointments for the four echoes. No clock reading during a release."""

import json
from fractions import Fraction as F
from itertools import combinations

import numpy as np

from .rail_masked import Sector
from .rail_scatter import HERE, RAYS, digest, live, read


def code(stop):
    """Scale amplitudes by (1+i)^n. The active integer pair has odd squared norms."""
    u, v, w = (1, 0), (0, 0), (0, 0)

    def plus_i(a, b):
        return a[0] - b[1], a[1] + b[0]

    out = [F(0)]
    for n in range(1, stop + 1):
        # The next partner is the previous idle site. It carries an extra 1+i.
        u, v, w = plus_i(w, w), plus_i(v, u), plus_i(u, v)
        nums = [a * a + b * b for a, b in (u, v, w)]
        assert sum(nums) == 2**n and all(q % 2 for q in nums[1:])
        out.append(F(nums[1], 2**n))
    return out


def counters(g, labels):
    """Name the two neutral contacts in supplied priority order, at each pilot holder."""
    busy = set(labels)
    out = []
    for a, b in RAYS:
        spare = next(h for h in g.rows[a] if h > 0 and h != b and h not in busy)
        assert not busy.intersection((a, b, spare))
        busy.update((a, b, spare))
        assert b in g.rows[a] and a in g.rows[b] and a in g.rows[spare]
        out.append((b, a, spare))
    return out


def registered(path, n):
    u, a, w = path
    s = Sector([(u, a), (a, w)], {u: 4, a: 0, w: 0}, [0, 0])
    j = s.owners.index(a)
    return [
        sum(v for z, v in s.distribution(t).items() if z[j] == 4) for t in range(n + 1)
    ]


def make():
    _c, g, _, _, _, _, labels = live.inputs()
    paths = counters(g, labels)
    # Independent terminal ensembles, shuffled locally. The only decoded input is the home count.
    seed = 2026121681
    rng = np.random.default_rng(seed)
    trials = 2**20
    n = 8
    p = code(n)
    gap = min(abs(a - b) for a, b in combinations(p, 2))
    rows = []
    for path in paths:
        prob = registered(path, n)
        assert max(abs(a - b) for a, b in zip(prob, p, strict=True)) < 1e-13
        order = rng.permutation(n + 1).tolist()
        counts = rng.binomial(trials, [prob[k] for k in order]).tolist()

        def recover(m):
            return min(range(n + 1), key=lambda j: abs(p[j] - F(m, trials)))

        decoded = list(map(recover, counts))
        assert decoded == order
        err = max(abs(F(m, trials) - p[k]) for k, m in zip(order, counts, strict=True))
        assert err < gap / 2
        rows.append(
            {
                "neutral_path": path,
                "home_counts": counts,
                "decoded": decoded,
                "truth": order,
                "max_error": str(err),
            }
        )
    return {
        "scope": "2a. Neutral sector of registered v4. Simulated terminal copies at four local homes. Joint reading requires the proposed common appointments, no time unit inferred.",
        "source": read("rail_live")["source"],
        "inputs": {
            s: digest(HERE / s) for s in ("rail_scatter.json", "../../dynamics.py")
        },
        "seed": seed,
        "trials": trials,
        "centre_probability": list(map(str, p)),
        "gap": str(gap),
        "rows": rows,
        "two_site_control": ["1", "1/2", "0", "1/2", "1"],
        "nonselective_centre_measurement_after_one_at_three": "3/8",
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=2))
