"""Continuous first-return windows on the two measured Level 202 guides."""

import json
from itertools import combinations, permutations
from math import exp

import numpy as np
from flint import acb_mat, ctx

from . import strand_clock, strand_motion
from .registration import HERE, digest

CYCLE = ("BC", "BE", "DE", "CD")
NAMES = strand_motion.NAMES
SEED = 202612161456


def blocks():
    s, _, y, _ = strand_motion.apparatus()
    labels = np.array(strand_motion.JOINT)[y, 0]
    groups = [np.flatnonzero(labels == j) for j in range(10)]
    assert all(len(r) == 12 for r in groups)
    reachable = np.eye(len(y), dtype=bool)
    for layer in s.layers:
        for k in layer:
            reachable |= reachable[s.swaps[k]]
    with ctx.workprec(160):
        U = strand_clock.enclose(s)
        first = U.tolist()
        second = (U * U).tolist()
        mask = np.eye(10, dtype=bool)

        def get(R, a, b):
            return acb_mat([[R[u][v] for v in groups[a]] for u in groups[b]])

        def floor(A):
            H = (A.transpose().conjugate() * A).tolist()
            lower = [
                row[k].real - sum(abs(v) for j, v in enumerate(row) if k != j)
                for k, row in enumerate(H)
            ]
            return min(np.nextafter(float(t.lower()), -np.inf) for t in lower)

        # Test all off-diagonal first supports on the full 12-order source.
        all_lows = []
        for i, j in permutations(range(10), 2):
            A = get(first, i, j)
            mask[i, j] = reachable[np.ix_(groups[j], groups[i])].any()
            if mask[i, j]:
                all_lows.append(floor(A))
                assert all_lows[-1] > 0
            else:
                assert all(v.is_zero() for row in A.tolist() for v in row)
        lows = []
        for i, a in enumerate(CYCLE):
            r = []
            for seq, b in [(first, CYCLE[(i + 1) % 4]), (second, CYCLE[i - 1])]:
                u, v = NAMES.index(a), NAMES.index(b)
                assert mask[u, v] == (seq is first)
                A = get(seq, u, v)
                value = floor(A)
                assert value > (0.12494 if seq is first else 0.001548)
                r.append(value)
            lows.append(r)
        indices = [NAMES.index(t) for t in CYCLE]
        for i, j in permutations(indices, 2):
            if not mask[i, j]:
                assert floor(get(second, i, j)) > 0
    return mask, lows, min(all_lows)


def metrics(mask):
    # Symmetric triangle metric, one common deadline and signed origins.
    # Durations 7,8,9 with threshold 8. The diagonal uses duration zero.
    tests = 0
    for triple in combinations(range(10), 3):
        q = mask[np.ix_(triple, triple)]
        d = np.where(q & q.T, 7, np.where(q | q.T, 8, 9))
        np.fill_diagonal(d, 0)
        for order in permutations(range(3)):
            h = np.array(order) / 8
            times = d + h[:, None] - h[None, :]
            if np.array_equal(times <= 8, q):
                tests += 1
                break
        else:
            raise AssertionError(triple)
    cycles = []
    for a in permutations(range(10), 4):
        if min(a) == a[0] and all(
            mask[a[i - 1], j] and not mask[j, a[i - 1]] for i, j in enumerate(a)
        ):
            cycles.append([NAMES[j] for j in a])
    assert list(CYCLE) in cycles and tests == 120
    ix = [NAMES.index(t) for t in CYCLE]
    q = mask[np.ix_(ix, ix)]
    direct = np.where(q, 7, 9)
    np.fill_diagonal(direct, 0)
    assert all(
        direct[i, j] <= direct[i, k] + direct[k, j]
        for i, j, k in permutations(range(4), 3)
    )
    return {
        "triples_fitted": tests,
        "cycles": cycles,
        "asymmetric_durations_threshold_8": direct.tolist(),
    }


def fit(data):
    assert data["order"] == ["AB", "BC", "CD", "AD"]
    t = np.array(data["first_returns"])
    h = np.array([0, 0.25, 0, 0.25])
    clock = np.array(data["clock"])
    gaps = []
    for arm in data["paired_ruler"].values():
        d = np.array(arm["distance"])
        q = 2.56 * (0.8 * d / d[0, 1] + h[:, None] - h[None, :])
        for i, j in permutations(range(4), 2):
            n = t[i, j]
            gaps.extend([q[i, j] - clock[n - 1, 1], clock[n, 0] - q[i, j]])
    margin = float(min(gaps))
    assert margin > 0.1
    return margin


def geometry(archive):
    answers = {}
    for name in ("birth", "changed"):
        branch = {}
        for home, rec in archive["trials"][name]["readings"].items():
            p = np.array(rec["calibrated"]["positions"])[
                [NAMES.index(k) for k in CYCLE]
            ]
            lengths = np.linalg.norm(p - np.roll(p, -1, axis=0), axis=1)
            # Distances between geometric centres, without using a width axis.
            centre = np.linalg.norm(p[:, 1:] - np.roll(p[:, 1:], -1, axis=0), axis=1)
            c, b = centre[:2]
            x, y = p[1, 0] - p[0, 0], p[0, 0] - p[2, 0]
            assert abs(p[0, 0] - p[3, 0]) < 1e-13
            assert x > 0 and y > -1e-13
            np.testing.assert_allclose(centre, [c, b, c, b], rtol=0, atol=2e-13)
            np.testing.assert_allclose(
                lengths,
                [np.hypot(c, x), np.hypot(b, x + y), np.hypot(c, y), b],
                rtol=0,
                atol=2e-13,
            )
            delta = lengths @ np.array([-1, 1, -1, 1])
            if name == "birth":
                assert delta > 0.11193 and b - c > 0.04163
            else:
                assert max(abs(delta), abs(b - c), abs(y)) < 2e-13
            branch[home] = {
                "b": float(b),
                "c": float(c),
                "x": float(x),
                "y": float(y),
                "lengths": lengths.tolist(),
                "contrast": float(delta),
            }
        answers[name] = branch
    return answers


def recorded(data):
    base = data["fresh_counts"]
    n = base["N"]
    assert n == 65536 and base["target_order"] == NAMES
    rng = np.random.default_rng(SEED)
    s, _, y, _ = strand_motion.apparatus()
    labels = np.array(strand_motion.JOINT)[y, 0]
    U = strand_motion.unitary(s)
    counts = []
    for i, w in enumerate(CYCLE):
        if w in data["order"]:
            rows = base["counts"][data["order"].index(w)]
        else:
            a = np.eye(len(y))[:, labels == NAMES.index(w)] / np.sqrt(12)
            rows = []
            for _ in range(2):
                a = U @ a
                p = np.bincount(labels, np.sum(abs(a) ** 2, axis=1), minlength=10)
                rows.append(rng.multinomial(n, p).tolist())
        forward = NAMES.index(CYCLE[(i + 1) % 4])
        reverse = NAMES.index(CYCLE[i - 1])
        assert rows[0][reverse] == 0 and rows[1][reverse] > 0
        assert rows[0][forward] / n - 0.012 > 370 * 0.0003
        counts.append(rows)
    return {
        "source_order": list(CYCLE),
        "target_order": NAMES,
        "new_starts": ["BE", "DE"],
        "seed": SEED,
        "N": n,
        "counts": counts,
        "first_stop_failure_bound": 40 * (exp(-2 * n * 0.012**2) + (1 - 0.0003) ** n),
    }


def make():
    a, b = HERE / "pair_transit.json", HERE / "native_echo.json"
    data = json.loads(a.read_bytes())
    arch = json.loads(b.read_bytes())
    assert data["inputs"][b.name] == digest(b)
    mask, lows, min_first = blocks()
    return {
        "source": data["source"],
        "inputs": {p.name: digest(p) for p in [a, b]},
        "old_bin_margin": fit(data),
        "first_support": mask.astype(int).tolist(),
        "off_diagonal_first_floor": min_first,
        "placements": NAMES,
        "cycle": list(CYCLE),
        "forward_first_and_reverse_second_floors": lows,
        "metric_test": metrics(mask),
        "ruler": geometry(arch),
        "simulated": recorded(data),
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=1, allow_nan=False))
