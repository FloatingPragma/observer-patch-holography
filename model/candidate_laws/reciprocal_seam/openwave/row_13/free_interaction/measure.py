"""Decode ordered holders from three signed, mixed free phase advances."""

import argparse
from fractions import Fraction as F
from itertools import combinations, product
import json
from pathlib import Path

import networkx as nx
import numpy as np

from ..bounded_drive import drive as b

HERE = Path(__file__).resolve().parent
GRID = 10**12
TRIANGLE = ((0, 1, 3, 4), (3, 5, 6, 7), (6, 8, 0, 2))


def mixed(h, s, slots):
    i, j, k, end = [s[v] for v in slots]
    return int(h[i, k] - h[i, end] - h[j, k] + h[j, end])


def unsigned_index(m):
    # All unordered dipoles in both roles. No adjacency condition.
    x, y = np.array(list(combinations(range(80), 2))).T
    h = np.array(m.exact * GRID // m.den, dtype=np.int64)
    D = h[x] - h[y]
    return x, y, D[:, x] - D[:, y]


def candidates(index, m, target, width):
    x, y, M = index
    # Each entry has rounding error below 1/GRID.
    rows, cols = np.nonzero(np.abs(np.abs(M) - abs(target)) <= int(width) + 4)
    for r, c in zip(rows, cols, strict=True):
        t = tuple(map(int, (x[r], y[r], x[c], y[c])))
        if len(set(t)) != 4:
            continue
        i, j, k, end = t
        v = mixed(m.exact, t, range(4)) * GRID
        for sign in (1, -1):
            if abs(sign * v - m.den * target) <= m.den * width:
                a, c1 = (k, end) if sign > 0 else (end, k)
                yield (i, j, a, c1)
                yield (j, i, c1, a)


def decode(index, m, values, width):
    rec = [list(candidates(index, m, t, width)) for t in values]
    matches = []
    last = {}
    for e, f, a, c in rec[2]:
        last.setdefault((e, a), []).append((f, c))
    for a, b0, c, d in rec[0]:
        for k, end, e, t in rec[1]:
            if c != k:
                continue
            for f, r in last.get((e, a), []):
                s = (a, b0, r, c, d, end, e, t, f)
                if len(set(s)) == 9:
                    matches.append(s)
    return list(map(len, rec)), matches


WAITS = (1, 16, 256, 4096, 65536)
ERROR = F(1, 10**7)
ANGLE = F(1, 10000)
RESERVE = F(1, 20000)
HOLD = (1, 2, 4, 5)


def supports():
    from ....electric import repair_terms

    stationary = 0
    strict = []
    for a, d in product(range(7), repeat=2):
        terms = repair_terms(a, d, 5)
        if (a, d) in ((0, 6), (6, 0)):
            assert all({t.left, t.right} == {4, 5} for t in terms)
            strict.append(sorted({t.flux - 5 for t in terms}))
        else:
            (t,) = terms
            assert (t.left, t.right, t.flux, t.amplitude) == (a, d, 5, 1)
            stationary += int(a in range(1, 6) or d in range(1, 6))
    assert stationary == 45 and strict == [[-3, 0], [0, 3]]
    return dict(single_inputs=stationary, strict_changes=strict)


def phase_budget(data, g, c, m, prior, design, store, name, form):
    spec = data[name]
    R = F(spec["residual_radius"])
    if form == "launch":
        r = R / 6
        t = 2 * r
    else:
        _, A, _, q = b.run_route(g, c, m, prior[name], spec, design, form)
        r = (R + max(b.root(x @ A @ x) for x in q)) / 6
        r += F(store[name][form]["supply_distance_upper"], store["unit"])
        C = b.same_meter(m, c, g, prior[name][form]["end"])
        t = max(
            4 * b.root(C[i, i] + C[j, j] - 2 * C[i, j]) / 6
            for i, j in combinations(range(9), 2)
        )
    base = 1 - 2 * r - t * t / 2
    e = 2 * r * t + r * r
    assert base - e > F(99, 100) and e / (base - e) + RESERVE < ANGLE, (
        float(r),
        float(t),
    )
    return dict(
        input_radius_pp12=b.up(r),
        detector_pp12=b.up(t),
        visibility_pp12=int((base - e) * GRID),
        phase_error_pp12=b.up(e / (base - e)),
    )


def rectangle(spec, sites, m, slots):
    """Make the comparison on launch words. Keep the unused group fixed."""
    i, j, k, end = slots
    assert i // 3 == j // 3 and k // 3 == end // 3 and i // 3 != k // 3
    positive = spec["rows"][0]["q"][9] == -3
    labels = (-3, 0, 0) if positive else (-3, -3, 0)
    third = 3 * (3 - i // 3 - k // 3)
    lookup = {tuple(row["q"]): t for t, row in enumerate(spec["rows"])}
    word_ids = []
    prices = []
    for u, v in product((i, j), (k, end)):
        q = [1] * 9 + [-3 if positive else 0]
        q[u], q[v], q[third] = labels
        word_ids.append(lookup[tuple(q)])
        assert sum(q) == 0
        x = np.array(q, dtype=object)
        prices.append(int(x @ m.exact[np.ix_(sites, sites)] @ x))
    scale = (labels[0] - 1) * (labels[1] - 1)
    num = prices[0] - prices[1] - prices[2] + prices[3]
    val = F(num, 2 * scale * m.den)
    assert val == F(mixed(m.exact, sites, slots), m.den)
    assert abs(val) * scale / 54 + 4 * ANGLE < 3
    assert 54 * 4 * ANGLE / (scale * WAITS[-1]) + F(1, GRID) < ERROR
    assert all((n // t + 1) * 4 * ANGLE < 3 for t, n in zip(WAITS, WAITS[1:]))
    return dict(
        words=word_ids,
        scale=scale,
        mixed_pp12=round(val * GRID),
        phase_pp12=round(-val * scale * GRID / 54),
    )


def connected(g, s):
    return nx.is_connected(g.subgraph(s[:9]))


def study(index, data, g, c, m, prior, design, store, name, form):
    s = prior[name]["start"] if form == "launch" else prior[name][form]["end"]
    bound = phase_budget(data, g, c, m, prior, design, store, name, form)
    probes = [rectangle(data[name], s, m, slots) for slots in (*TRIANGLE, HOLD)]
    observed = [p["mixed_pp12"] for p in probes[:3]]
    assert min(map(abs, observed)) > 2 * ERROR * GRID
    sizes, fine = decode(index, m, observed, 2 * ERROR * GRID)
    assert fine == [tuple(s[:9])]
    _, coarse = decode(index, m, observed, 20 * ERROR * GRID)
    internal = [z for z in coarse if all(connected(g, z[i : i + 3]) for i in (0, 3, 6))]
    assert internal == fine and len(coarse) > 1
    assert connected(g, fine[0]) == (form != "apart")
    predicted = round(F(mixed(m.exact, fine[0], HOLD) * GRID, m.den))
    assert predicted == probes[-1]["mixed_pp12"]
    return dict(
        **bound,
        records=probes,
        decoded=fine[0],
        connected=connected(g, s),
        possible_quartets=sizes,
        coarse=len(coarse),
        coarse_connected=sum(connected(g, z) for z in coarse),
        coarse_intact=len(internal),
        prediction_pp12=predicted,
    )


def compute(archive=False):
    data, g, c, m, prior, design = b.setup(archive)
    L = c.D @ c.D.T
    assert np.array_equal(L[1:, 1:] @ m.exact[1:, 1:], np.eye(79, dtype=object) * m.den)
    assert (
        m.exact.diagonal()[:, None] + m.exact.diagonal() - 2 * m.exact
    ).max() < 6 * m.den
    store = json.loads((b.HERE / "result.json").read_text())
    assert store["previous_sha256"] == b.digest(b.d.HERE / "result.json")
    assert store["pulses_sha256"] == b.digest(b.HERE / "pulses.json")
    idx = unsigned_index(m)
    out = dict(
        release=data["release"],
        manifest_sha256=prior["manifest_sha256"],
        archive_sha256=prior["archive_sha256"],
        drive_sha256=b.digest(b.HERE / "result.json"),
        waits=WAITS,
        slots=(*TRIANGLE, HOLD),
        unit=GRID,
        error_pp12=int(ERROR * GRID),
        **supports(),
    )
    for name in b.CASES:
        out[name] = {
            form: study(idx, data, g, c, m, prior, design, store, name, form)
            for form in ("launch", *b.FORMS)
        }
    return json.loads(json.dumps(out))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--archive", action="store_true")
    ap.add_argument("--write", action="store_true")
    args = ap.parse_args()
    raw = json.dumps(compute(args.archive), indent=2) + "\n"
    path = HERE / "result.json"
    if args.write:
        path.write_text(raw)
    assert path.read_text() == raw
    print("Three mixed phase records recover all six ordered nines.")
