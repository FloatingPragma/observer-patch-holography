"""Independent charge connectivity and matched work from the verified deliveries."""

import json
from pathlib import Path

import numpy as np
import pytest
from scipy.linalg import solve
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components

from ...chime import memory, sphere
from ...unison_loom import balance
from .. import records

HERE = Path(__file__).parent
PINS = {
    "quiet": "29d3bfdc11fa1de0e9c97343b57899851428d9b0a731b8cc04f033958bfcee9b",
    "repeat": "d6c008d7a9ad4bdb108312bb9aa0ecf3d83973d9c9ceca20848bc6f769b3270d",
}


def graph(info, tape):
    # One vertex per comparison joins its occupied legs, regardless of sign.
    # Join successive vertices along a home exactly when the common leg
    # carries a discrepancy. There is no global serialization in this graph.
    T, n, _ = tape["lab"].shape
    edges, _, slots, _ = memory.chart(info)
    m = len(edges)
    address = np.full((n, n), -1)
    address[np.arange(n)[:, None], info["neighbors"]] = slots
    peer = tape["lab"].transpose(1, 0, 2).reshape(n, -1)
    home = np.arange(n)[:, None]
    ids = address[home, peer] + np.repeat(np.arange(T) * m, 3)
    np.testing.assert_array_equal(np.bincount(ids.ravel()), 2)
    code = sphere._codes(info).astype(int)
    old, other, new = code // 27, code // 9 % 3, code // 3 % 3
    np.testing.assert_array_equal(new[:, :-1], old[:, 1:])
    active = new[:, :-1] != 1
    i, j = ids[:, :-1][active], ids[:, 1:][active]
    adj = csr_matrix((np.ones(len(i)), (i, j)), shape=(T * m, T * m))
    size, labels = connected_components(adj, directed=False)
    root = labels[ids[:, 0]]
    origin = np.flatnonzero(old[:, 0] != 1)
    terminal = labels[ids[:, -1]][new[:, -1] != 1]
    survivors = np.bincount(terminal, minlength=size)
    loss = np.bincount(labels[ids[(old == 2) & (other == 0)]], minlength=size)
    lower = home < peer
    flux = np.empty(T * m, int)
    flux[ids[lower]] = (new - old)[lower]
    np.testing.assert_array_equal(flux[ids[~lower]], (old - new)[~lower])
    moves = np.bincount(labels[flux != 0], minlength=size)
    kind = np.zeros(size, int)
    groups = []
    for component in np.unique(root[origin]):
        starts = origin[root[origin] == component]
        remaining = int(survivors[component])
        pairs = int(loss[component])
        count = int(moves[component])
        assert len(starts) == remaining + 2 * pairs and count >= pairs
        if not remaining:
            assert np.sum(old[starts, 0] == 0) == pairs
            kind[component] = 1 if count == pairs else 2
        groups.append(
            dict(initial=starts.tolist(), survivors=remaining, pairs=pairs, moves=count)
        )
    assert sum(g["moves"] for g in groups) == np.count_nonzero(flux)
    assert sum(g["pairs"] for g in groups) == info["strict_repairs"]
    return groups, flux.reshape(T, m), np.where(flux, kind[labels], 0).reshape(T, m)


def prices(info, tape, f, weights):
    """Direct detector weights, with an independent temporal sine transform."""
    y = (tape["lo"] + tape["hi"]) / 2
    y = np.vstack([y[1:], tape["close"][-1]])
    z = tape["rate"] @ np.array([0, 0.4, 0, -0.6])
    D = balance.design(info)[0]
    C = balance.loops(info, D)
    B = csr_matrix(2 * C / abs(C).sum(axis=0))
    loop = np.cumsum(f - z @ B.T, axis=0)
    # Orthogonal gradient projection in a grounded graph Laplacian.
    ground = csr_matrix(D[1:])
    potential = solve(
        (ground @ ground.T).toarray(), ground @ np.cumsum(f, axis=0).T, assume_a="pos"
    )
    gradient = potential.T @ ground
    g = f * weights
    before = np.vstack([np.zeros_like(g[:1]), gradient[:-1]])
    yield "gauss", np.sum(g * (before + gradient)) / 12
    T = len(f)
    angle = np.pi * (np.arange(T) + 0.5) / (T + 0.5)
    U = 2 * np.sin(np.arange(1, T + 1)[:, None] * angle) / np.sqrt(2 * T + 1)
    d = 4 * np.sin(angle / 2) ** 2
    b, Q = np.linalg.eigh((B.T @ B).toarray())
    alpha = 13 / 25
    for name in ("first", "mid"):
        lag = np.vstack([g[1:], np.zeros_like(g[:1])])
        w = lag / 6 if name == "first" else (g + lag) / 12
        offset = np.sum(g * f) / 12 if name == "first" else 0.0
        # Solve A' A u = alpha (w-u) B B' for the optimal opening weights.
        corners = (U.T @ (w @ B) @ Q) * alpha / (d[:, None] + alpha * b)
        u = (U @ corners @ Q.T) @ B.T
        delta = np.diff(u, axis=0, prepend=np.zeros_like(u[:1]))
        check = -np.diff(delta, axis=0, append=np.zeros_like(u[:1]))
        np.testing.assert_allclose(check, alpha * ((w - u) @ B) @ B.T, atol=1e-10)

        def estimate(points):
            other = w - points
            ring = -np.cumsum(other[::-1], axis=0)[::-1] @ B
            value = offset + np.sum(points * y + other * loop)
            noise = np.r_[np.sqrt(3) * points.ravel(), np.sqrt(39) * ring.ravel() / 5]
            return value, noise

        direct = estimate(w)
        independent = estimate(np.zeros_like(w))
        yield (
            name,
            dict(
                opening=direct,
                loop=independent,
                joint=estimate(u),
                difference=(direct[0] - independent[0], direct[1] - independent[1]),
            ),
        )


def ordered(groups):
    return sorted(groups, key=lambda g: g["initial"])


def audit(info, tape):
    groups, f, cls = graph(info, tape)
    fast = sum(
        g["pairs"] for g in groups if not g["survivors"] and g["moves"] == g["pairs"]
    )
    slow = sum(
        g["pairs"] for g in groups if not g["survivors"] and g["moves"] > g["pairs"]
    )
    result = {}
    if fast and slow:
        w = np.asarray([0.0, -1 / fast, 1 / slow])[cls]
        np.testing.assert_allclose(
            w.sum(),
            sum(
                g["moves"]
                for g in groups
                if not g["survivors"] and g["moves"] > g["pairs"]
            )
            / slow
            - 1,
            atol=1e-10,
        )
        result = dict(prices(info, tape, f, w))
    return groups, f, cls, result


@pytest.mark.parametrize(("name", "starts"), [("quiet", 12), ("repeat", 24)])
def test_cost(name, starts):
    from . import read

    archive = json.loads((HERE / "result.json").read_bytes())
    root = HERE.parent / name / "sample"
    assert archive["plans"] == records.booking.digest(HERE / "PLAN.md")
    assert archive["manifests"] == PINS
    assert records.booking.digest(root / "manifest.json") == PINS[name]
    rows = []
    seen = set()
    for key, info, tape in records.cases(root):
        law, label, setting = key.split("/")
        assert (law, setting) == ("shuttle", "quiet") and label not in seen
        seen.add(label)
        row = archive["cases"][label]
        groups, f, cls, results = audit(info, tape)
        _, f0, cls0, live = read.group(info, tape)
        assert ordered(groups) == ordered(row["groups"]) == ordered(live)
        np.testing.assert_array_equal(f, f0)
        np.testing.assert_array_equal(cls, cls0)
        for k, c in [("fast", 1), ("slow", 2)]:
            ids = cls == c
            assert np.sum(ids) == sum(
                g["moves"]
                for g in groups
                if not g["survivors"] and (g["moves"] == g["pairs"]) == (c == 1)
            )
            assert row[k] == sum(
                g["pairs"]
                for g in groups
                if not g["survivors"] and (g["moves"] == g["pairs"]) == (c == 1)
            )
        if not results:
            assert "first" not in row and "mid" not in row
            continue
        rows.append(row)
        np.testing.assert_allclose(results["gauss"], row["gauss"], atol=1e-10)
        for price in ("first", "mid"):
            for k, (value, vector) in results[price].items():
                expected = row[price][k]
                np.testing.assert_allclose(
                    [value, np.linalg.norm(vector)],
                    [expected["value"], expected["se"]],
                    rtol=1e-9,
                    atol=1e-10,
                )
    totals = archive["panels"][name]
    assert len(seen) == totals["starts"] == starts and len(rows) == totals["eligible"]
    for k in ("fast", "slow"):
        assert totals[k] == sum(r[k] for r in rows)
    np.testing.assert_allclose(totals["gauss"], np.mean([r["gauss"] for r in rows]))
    for price in ("first", "mid"):
        for k, observed in totals[price].items():
            values, errors = np.array(
                [[r[price][k][f] for f in ("value", "se")] for r in rows]
            ).T
            np.testing.assert_allclose(
                [values.mean(), np.linalg.norm(errors) / len(rows)],
                [observed["value"], observed["se"]],
            )
