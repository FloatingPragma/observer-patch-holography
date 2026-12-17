"""A reciprocal pulse comparison on XABCDEY from the registered face operator."""

import json
from fractions import Fraction as F
from itertools import combinations, pairwise, product
from math import lcm

import numpy as np

from . import dial_field
from .registration import HERE, digest

NAMES = "XABCDEY"
PAIRS = ("XA", "AB", "BD", "DE", "EY")
DEN = (6, 108, 11664)


def read(name):
    return json.loads((HERE / f"{name}.json").read_bytes())


def window():
    src = read("strand_seven")
    chart = read("strand_chart")
    assert digest(HERE / "strand_chart.json") == src["chart"]
    for key in ("manifest_sha256", "run", "seed", "release"):
        assert src[key] == chart[key]
    ids = src["guide"]
    setup = chart["cases"]["second"]
    assert setup["guide"] == ids[1:6] and chart["depth"] == 5
    adj = {a: r[:3] for a, *r in setup["rows"]}
    ports = {a: r[3:] for a, *r in setup["rows"]}
    for (a, b), (p, q, i, j, k) in zip(pairwise(ids), src["links"], strict=True):
        assert adj[a][i] == b and adj[b][j] == a and k > 0
        assert ports[a][i] == p and ports[b][j] == q
    cells = dial_field.rings(ids[1:6], adj.__getitem__, chart["depth"])
    edges = sorted({e for _, _, col in cells for e in col})
    C = np.zeros((len(edges), len(cells)), np.int64)
    for k, (_, _, col) in enumerate(cells):
        for e, sgn in col.items():
            C[edges.index(e), k] = sgn
    area = np.array([a for _, a, _ in cells])
    dep = np.array([k for k, _, _ in cells])
    # Unit local outward links. The blocked slot at C has zero weight.
    U = np.zeros((21, len(edges)), np.int64)
    for i, a in enumerate(ids):
        for j, b in enumerate(adj[a]):
            if b > 0:
                U[3 * i + j, edges.index(tuple(sorted((a, b))))] = 1 if a < b else -1
    slots = [3 * i + r[2] for i, r in enumerate(src["links"])]
    return src, C, area, dep, U, slots


def response(C, area, depth, U):
    P = U @ C
    assert not P.reshape(7, 3, -1).sum(axis=1).any()
    # Launch uses only incident faces. Each subsequent write traverses
    # at most one more face. The last possible depth is three.
    G = C.T @ C
    incident = P.any(axis=0)
    assert depth[incident].max() == 1 and not (2 % area[incident]).any()
    W = P * (2 // area)
    Y = W @ G
    adjacent = Y.any(axis=0)
    assert depth[adjacent].max() <= 2 and not (12 % area[adjacent]).any()
    assert depth[(Y @ G).any(axis=0)].max() <= 3
    m = W @ P.T
    n = Y @ W.T
    t = (Y * (12 // area)) @ Y.T
    levels = np.stack([m, 36 * m - n, 5832 * m - 432 * n + t])
    assert np.array_equal(levels, levels.transpose(0, 2, 1))
    return levels


def coefficients(levels, rx, tx):
    # Coefficients of the 1- or 2-channel determinant through degree two.
    H = [
        np.array([[F(int(M[i, j]), d) for j in tx] for i in rx], object)
        for M, d in zip(levels, DEN, strict=True)
    ]
    if len(tx) == 1:
        D = [m[0, 0] for m in H]
    else:
        D = [
            sum(
                H[k][0, 0] * H[n - k][1, 1] - H[k][0, 1] * H[n - k][1, 0]
                for k in range(n + 1)
            )
            for n in range(3)
        ]
    a, b, c = D
    assert a
    return a, b / a, c / a - (b / a) ** 2 / 2


def echo(levels, i, j):
    cross = coefficients(levels, i, j)
    back = coefficients(levels, j, i)
    x = coefficients(levels, i, i)
    y = coefficients(levels, j, j)
    return (
        cross[0] * back[0] / (x[0] * y[0]),
        *(cross[k] + back[k] - x[k] - y[k] for k in (1, 2)),
    )


def answers(levels, slots):
    scalar = {a: [k] for a, k in zip(NAMES[:-1], slots, strict=True)}
    narrow = {
        a + b: echo(levels, scalar[a], scalar[b]) for a, b in pairwise(NAMES[:-1])
    }
    assert narrow["XA"][1] == F(-2, 27) and narrow["AB"][1] == F(4, 27)
    assert narrow["BC"] == (1, 0, 0)
    # The two arms through the bivalent C give identical signed increments.
    assert np.array_equal(levels[:, slots[2]], levels[:, slots[3]])
    wide = {}
    for pair in PAIRS:
        i, j = map(NAMES.index, pair)
        options = [list(combinations(range(3 * k, 3 * k + 3), 2)) for k in (i, j)]
        result = {echo(levels, u, v) for u, v in product(*options)}
        assert len(result) == 1
        wide[pair] = result.pop()
    assert wide["XA"][1] / wide["AB"][1] == F(6, 11)
    assert wide["EY"][1] / wide["DE"][1] == F(5, 11)
    _, a, b = wide["XA"]
    _, c, d = wide["AB"]
    _, e, f = wide["DE"]
    witness = (a - c) * (f - d) - (e - c) * (b - d)
    assert e == c and d - f == F(1, 432) and witness == F(-5, 7776)
    return narrow, wide, witness


def five(C, area, depth, U):
    # Unroll the exact face recursion. Rescale each extra step by k.
    P = U @ C
    w = lcm(*area)
    k = 9 * w
    Z = (P * (2 // area)).astype(object)
    back = 0 * Z
    L = (C.T @ C) * (w // area)
    result = []
    for n in range(5):
        assert depth[Z.any(axis=0)].max() <= n + 1
        H = Z @ P.T
        assert np.array_equal(H, H.T)
        result.append(H)
        if n < 4:
            Z, back = 2 * k * Z - k * k * back - Z @ L, Z
    return result, k


def orders(C, area, depth, U, R):
    H, k = five(C, area, depth, U)
    for n in range(3):
        assert np.array_equal(H[n] * DEN[n], R[n].astype(object) * (6 * k**n))
    # An arbitrary nonzero response, including the bivalent holder C.
    first = np.zeros((7, 7), int)
    positive = []
    for i, j in product(range(7), repeat=2):
        for n, M in enumerate(H):
            col = M[3 * i : 3 * i + 3, 3 * j : 3 * j + 3]
            if col.any():
                first[i, j] = n + 1
                positive.append(F(int(abs(col).max()), 6 * k**n))
                break
    assert first.min() == 1 and min(positive) > F(1, 10**5)
    # The first nonzero determinant coefficient uses only recorded samples.
    active = "XABDEY"
    table = []
    bound = F(0)
    eps = F(1, 2000000)
    for s, t in product(active, repeat=2):
        i, j = map(NAMES.index, (s, t))
        cols = [M[3 * i : 3 * i + 2, 3 * j : 3 * j + 2] for M in H]
        weight = F(0)
        for n in range(5):
            weight += sum(F(abs(int(x)), 6 * k**n) for x in cols[n].flat)
            det = sum(
                cols[m][0, 0] * cols[n - m][1, 1] - cols[m][0, 1] * cols[n - m][1, 0]
                for m in range(n + 1)
            )
            bound = max(bound, weight * eps + 2 * (n + 1) * eps**2)
            if det:
                z = F(det, 36 * k**n)
                break
        else:
            raise ValueError("No two-channel response")
        assert n + 1 == max(1, abs(active.index(s) - active.index(t)))
        if n:
            assert z == F(-1, 2 * 9 ** (n + 1))
        assert abs(z) > F(8, 10**6)
        table.append([s + t, n + 1, str(z)])
    assert bound < F(11, 10**7)
    return {
        "any_first": first.tolist(),
        "weakest_first": str(min(positive)),
        "two_slot_leading": table,
        "det_error": float(bound),
    }


def receipt():
    src, C, area, depth, U, slots = window()
    R = response(C, area, depth, U)
    narrow, wide, witness = answers(R, slots)
    rulers = read("field_seven")
    timing = orders(C, area, depth, U, R)
    offsets = np.array([0.437, 0.005, 0.005, 0.005, 0.005, 0.005, 0.437])
    active = [0, 1, 2, 4, 5, 6]
    entry = np.array(timing["any_first"])[np.ix_(active, active)]
    determinant = np.array([n for _, n, _ in timing["two_slot_leading"]]).reshape(6, 6)
    second = determinant - entry + 1
    assert (second >= entry).all()
    zlags = np.array([0.26, 0.34, 0.026, 0.026, 0.34, 0.26])
    second_margins = []
    margins = []
    targets = {}
    for name, p in rulers["panels"].items():
        targets[name] = p["XA_to_AB"]
        for z, key in zip(
            [F(8, 15), F(2, 3)], ["ranges_squared", "whole_tap_squared"], strict=True
        ):
            d = np.array(p[key])
            np.testing.assert_allclose(d[0, 1] / d[1, 2], float(z), rtol=0, atol=1e-12)
            np.testing.assert_allclose(d, np.flip(d), rtol=0, atol=1e-12)
            # Same proposed latency and scale for both rulers.
            fit = 0.259 * np.sqrt(d) + offsets[:, None] + offsets[None, :]
            margins.append(
                float(np.min(0.5 - abs(fit - np.array(timing["any_first"]) + 0.5)))
            )
            assert d[0, 6] / d[2, 4] < 4
            f2 = (
                0.365 * np.sqrt(d[np.ix_(active, active)])
                + zlags[:, None]
                + zlags[None, :]
            )
            second_margins.append(float(np.min(0.5 - abs(f2 - second + 0.5))))
    assert min(second_margins) > 0.02
    timing.update(
        second_index=second.tolist(),
        second_scale=0.365,
        second_offsets=zlags.tolist(),
        second_margin=min(second_margins),
    )
    assert min(margins) > 0.008
    timing.update(scale=0.259, local_offsets=offsets.tolist(), margin=min(margins))
    # A signed increment needs two placements, two readings each and scale 3.
    assert 6 / src["den"] < 0.5 / max(DEN)
    return {
        **{k: src[k] for k in ("guide", "manifest_sha256", "seed", "run", "release")},
        "inputs": {
            name: digest(HERE / name)
            for name in ["field_seven.json", "strand_chart.json", "strand_seven.json"]
        },
        "sites": NAMES,
        "incidence_shape": list(C.shape),
        "leading_guide_slots": slots,
        "write_denominators": DEN,
        "outward_numerators": R.tolist(),
        "timing": timing,
        "echo_columns": ["leading", "log_linear", "log_quadratic"],
        "charged_placement": {k: list(map(str, t)) for k, t in narrow.items()},
        "magnetic": {k: list(map(str, t)) for k, t in wide.items()},
        "calibrated_candidates": targets,
        "linear_ratios": ["6/11", "5/11"],
        "affine_minor": str(witness),
        "unit_response_decoding_radius": 1 / (2 * max(DEN)),
    }


if __name__ == "__main__":
    print(json.dumps(receipt(), indent=1, allow_nan=False))
