"""Interval certificates for terminal questions on the monitored five-site release."""

import json
from collections import Counter, defaultdict
from itertools import product

import numpy as np
from flint import acb_mat, arb, arb_mat, ctx

from . import local_strands as lens
from . import strand_motion as law
from .registration import HERE, digest

# Positions on ABCDE, not site identifiers.
LAYERS = ((1,), (0, 2), (3,))
HOMES = {"A": 0, "E": 4}
UNIT = acb_mat(np.eye(4, dtype=int).tolist())
WITNESSES = ((12, 15, 21, 21), (12, 6, 15, 24), (12, 18, 27, 27), (12, 6, 15, 21))
SCALE = 10**12


def adj(x):
    return x.conjugate().transpose()


def weak(x):
    row = lens.feature(x)
    assert all(q.contains(0) for q in row[4:])
    return row[:4]


def signature(h):
    """Terminal order map up to a common scalar, using only integer prices.

    Track the two possible left-to-right weak orders between nearest-neighbour
    encounters. Store the ratio of diagonal factors by their formal exponents.
    """
    visits = 0
    intervals = [Counter()]
    q = [2, 4, 4, 2, 1]
    for end in h[1:]:
        target = [1] * 5
        for pair, role in zip(law.JOINT[end], (4, 2), strict=True):
            for i in law.born.SITES[pair]:
                target[i] = role
        for layer in LAYERS:
            # A charge-third prefix price for each weak order.
            costs = [
                [1 if a != 4 else next(g) for a in q]
                for g in [iter((0, -3)), iter((-3, 0))]
            ]
            m = intervals[-1]
            for k in range(4):
                if k not in layer:
                    m["price"] += 2 * (
                        sum(costs[0][: k + 1]) ** 2 - sum(costs[1][: k + 1]) ** 2
                    )
            for k in layer:
                crosses = sorted(q[: k + 1]) != sorted(target[: k + 1])
                if q[k] == q[k + 1]:
                    assert not crosses
                    if q[k] == 2:
                        visits += 1
                    else:
                        # The encounter matrix depends on how many colours precede it.
                        assert q[k] == 4
                        intervals.append(Counter({"encounter": k + 1}))
                    continue
                for sign, f in zip((1, -1), costs, strict=True):
                    a = sum(f[: k + 1]) ** 2
                    b = (sum(f[:k]) + f[k + 1]) ** 2
                    m["price"] += sign * (a + b)
                    m[("swap", abs(a - b)) if crosses else ("stay", a - b)] += sign
                if crosses:
                    q[k], q[k + 1] = q[k + 1], q[k]
        assert q == target
    return (
        h[-1],
        visits % 4,
        tuple(frozenset((a, b) for a, b in m.items() if b) for m in intervals),
    )


def transfers(s, w, event):
    lens.check_symmetry(s, w, event)
    bins = np.stack([np.flatnonzero(event == j) for j in range(30)])
    u = lens.clock.enclose(s)
    # Check the prefix prices and both end instruments in physical path order.
    charges = np.array([0, 1, 1, 1, 0, -3])[w]
    prefixes = np.cumsum(charges, axis=1)
    assert np.all(prefixes[:, 4] == 0)
    for layer, edges in zip(s.layers, LAYERS, strict=True):
        assert len(layer) == len(edges)
        for j in layer:
            t = s.swaps[j]
            k = next(i for i in range(4) if w[0, i] != w[t[0], i])
            assert k in edges
            perm = np.arange(5)
            perm[k], perm[k + 1] = k + 1, k
            np.testing.assert_array_equal(w[t], w[:, perm])
            np.testing.assert_array_equal(np.array(s.fluxes)[:, j], prefixes[:, k])
    blocks = []
    for js in bins:
        reach = set(js)
        for layer in s.layers:
            for k in layer:
                reach |= {s.swaps[k][j] for j in reach}
        blocks.append(
            {
                int(a): acb_mat([[u[int(i), int(j)] for j in js] for i in bins[a]])
                for a in sorted(set(event[list(reach)]))
            }
        )
    return u, bins, blocks


def propagate(blocks):
    leaves = {(law.ZERO,): UNIT}
    for _ in range(3):
        leaves = {
            (*h, j): t * b for h, b in leaves.items() for j, t in blocks[h[-1]].items()
        }
    return leaves


def probes(blocks, bins, w, d):
    obs = [acb_mat(np.diag((w[js, d] == 4).astype(int)).tolist()) for js in bins]
    rows = [weak(UNIT)]
    for _ in range(5):
        obs = [
            sum((adj(t) * obs[j] * t for j, t in block.items()), acb_mat(4, 4))
            for block in blocks
        ]
        rows.append(weak(obs[law.ZERO]))
    return rows


def rates(rows, F, p, selected, target):
    g = arb_mat([rows[0]] + [rows[i] for i in selected])
    assert abs(g.det()) > 0
    score = F * g.inv()
    y = [lens.probability(rows[t]) for t in selected]
    pred = (score * arb_mat([[1]] + [[float(q)] for q in y])).tolist()
    output_error = sum(abs(a[0] - b) for a, b in zip(pred, p, strict=True)) / 2
    # Exact operator norm from independent rate errors to TV.
    gain = max(
        lens.upper(
            sum(
                abs(t[0])
                for t in (score * arb_mat([[0]] + [[s] for s in signs])).tolist()
            )
            / 2
        )
        for signs in product([-1, 1], repeat=3)
    )
    return {
        "returns": selected,
        "means": list(map(float, y)),
        "det_lower": lens.lower(abs(g.det())),
        "TV_gain_upper": gain,
        "three_directions_affine": [float(t) for t in (target * g.inv()).tolist()[0]],
        "TV_float_replay_upper": lens.upper(output_error),
    }


def grid(prob):
    n = round(float(prob) * SCALE)
    assert abs(SCALE * prob - n) < 1
    return n


def classes(leaves, p, paths, U, bins, w, examples, keep):
    groups = defaultdict(list)
    for i, h in enumerate(paths):
        groups[signature(h)].append(i)
    reps = [m[0] for m in groups.values()]
    # Strict odd reference. The factor sqrt(2) cancels in the ratio.
    x = acb_mat([[1], [-1], [0], [0]])
    V = U**6
    comparison = {}
    for home, d in HOMES.items():

        def trit(c, d=d):
            out = []
            for js in bins:
                v = acb_mat(
                    [
                        [V[int(i), int(j)] for j in js]
                        for i in np.flatnonzero(w[:, d] == c)
                    ]
                )
                out.append(adj(v) * v)
            return out

        effects = [trit(1), trit(2)]
        readings = []
        for i in reps:
            h = paths[i]
            z = leaves[h] * x
            readings.append(
                [grid((adj(z) * e[h[-1]] * z)[0, 0].real / (2 * p[i])) for e in effects]
            )
        levels = np.array(readings)
        delta = np.abs(levels[:, None] - levels).max(2)
        np.fill_diagonal(delta, 2 * SCALE)
        assert delta.min() > 2
        held = {}
        for tag, item in examples.items():
            path = item["receivers"][home]["matched"]
            names = [law.name(j) for j in range(30)]
            key = signature(tuple(names.index(t) for t in path))
            i = list(groups).index(key)
            assert len(groups[key]) == 1
            assert abs(float(p[reps[i]]) - item["path_probability"]) < 1e-12
            held[tag] = {
                "path": path,
                "means_grid": readings[i],
                "gap_grid_lower": int(delta[i].min()) - 2,
            }
        comparison[home] = {"gap_grid_lower": int(delta.min()) - 2, "held": held}
    # Even the best measurement of one complete terminal system can spend
    # at most four units of effect trace in each orthogonal placement.
    budget = sum(
        sum(
            map(
                arb,
                sorted(
                    (lens.upper(p[i]) for i, h in enumerate(paths) if h[-1] == a),
                    reverse=True,
                )[:4],
            )
        )
        for a in range(30)
    )
    most = max(groups.values(), key=len)
    yes = [m for m in groups.values() if all(keep[m])]
    mixed = [m for m in groups.values() if any(keep[m]) and not all(keep[m])]
    assert len(mixed) == 12 and len(yes) == 94
    return {
        "multiplicities": {
            str(k): n for k, n in sorted(Counter(map(len, groups.values())).items())
        },
        "distinct": len(groups),
        "grid": SCALE,
        "extra_unmarked": 6,
        "local": comparison,
        "singletons_mass": float(sum(p[m[0]] for m in groups.values() if len(m) == 1)),
        "sorted_guess_ceiling": sum(
            max(float(p[i]) for i in m) for m in groups.values()
        ),
        "one_copy_upper": lens.upper(budget),
        "three_directions": {
            "definite_classes": len(yes),
            "definite_paths": sum(map(len, yes)),
            "definite_mass": float(sum(p[i] for m in yes for i in m)),
            "mixed_classes": len(mixed),
            "mixed_paths": sum(map(len, mixed)),
            "mixed_mass": float(sum(p[i] for m in mixed for i in m)),
            "equal_example": [
                [[law.name(a) for a in paths[i]], bool(keep[i])] for i in mixed[0]
            ],
        },
        "equal": [[law.name(a) for a in paths[i]] for i in most],
    }


def make():
    echo = json.loads((HERE / "native_echo.json").read_bytes())
    motion = json.loads(lens.MOTION.read_bytes())
    assert all(motion["source"][k] == v for k, v in echo["source"].items())
    s, w, event, x = law.apparatus()
    with ctx.workprec(192):
        u, bins, blocks = transfers(s, w, event)
        np.testing.assert_allclose(
            x[bins[law.ZERO]], np.array([1, -1, 0, 0]) / np.sqrt(2), atol=1e-14
        )
        leaves = propagate(blocks)
        paths = list(leaves)
        effects = [weak(adj(t) * t) for t in leaves.values()]
        F = arb_mat(effects)
        p = [lens.probability(e) for e in effects]
        assert len(p) == 754 and min(p) > 0 and sum(p).contains(1)
        rank = abs(arb_mat([effects[paths.index(h)] for h in WITNESSES]).det())
        assert rank > 0
        history = np.array(paths)
        X = law.sites()[:, history]
        sv = np.linalg.svd(X[:, :, 1:] - X[:, :, :1], compute_uv=False)[..., -1].min(0)
        keep = sv > 4 * np.sqrt(3) * law.RADIUS
        assert keep.sum() == 109
        target = arb_mat(
            [
                [
                    sum(q for q, b in zip(col, keep, strict=True) if b)
                    for col in zip(*effects, strict=True)
                ]
            ]
        )
        a, b, r, t = target.tolist()[0]
        mean = (a + b) / 2
        spread = (((a - b) / 2) ** 2 + r**2 + t**2).sqrt()
        local = {}
        for home, d in HOMES.items():
            obs = probes(blocks, bins, w, d)
            local[home] = {
                "scans": [rates(obs, F, p, t, target) for t in [(1, 2, 3), (3, 4, 5)]],
                "launch_dephasing_change": max(float(abs(q[2])) for q in obs[1:4]),
            }
        triple = motion["records"]["triple"]
        mass = sum(a for a, b in zip(p, keep, strict=True) if b)
        assert abs(float(mass) - triple["probability"]) < 1e-12
        return {
            "source": echo["source"],
            "inputs": {
                n: digest(HERE / n)
                for n in ["opening.json", "strand_motion.json", "native_echo.json"]
            },
            "scope": "2a to 2b. Calculated local probabilities on fresh monitored copies. No sampled terminal rates.",
            "histories": len(p),
            "witnesses": WITNESSES,
            "history_det_lower": lens.lower(rank),
            "homes": local,
            "three_directions": {
                "histories": int(keep.sum()),
                "probability": float(mass),
                "all_orders_interval": [
                    lens.lower(mean - spread),
                    lens.upper(mean + spread),
                ],
                "withheld_count": triple["shots"],
                "trials": law.SHOTS,
            },
            "conditional": classes(
                leaves, p, paths, u, bins, w, echo["histories"], keep
            ),
        }


if __name__ == "__main__":
    print(json.dumps(make(), indent=1))
