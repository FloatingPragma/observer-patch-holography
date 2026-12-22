"""Locate a stationary triplet by the launch port alone and predict held-out clocks."""

from fractions import Fraction as F
from itertools import combinations

import numpy as np

from . import cone, thermal

PORTS = list(thermal.PORTS)


def templates():
    """All matrix identities here use integers. The numerical inverse only proposes G."""
    links = (thermal.lottery() == 2).astype(int)
    steps = cone.distances(links)[0]
    L = 3 * np.eye(19, dtype=int) - links[1:, 1:]
    G = np.rint(60 * np.linalg.inv(L)).astype(int)
    np.testing.assert_array_equal(L @ G, 60 * np.eye(19, dtype=int))
    G = np.pad(G, ((1, 0), (1, 0)))
    np.testing.assert_array_equal(G[np.ix_(PORTS, PORTS)], 27 * np.eye(3) + 11)
    assert (G[PORTS].sum(axis=1) == 380).all()
    result = {}
    for b in np.flatnonzero(steps >= 2):
        ends = np.flatnonzero(links[b])
        B = np.eye(20, dtype=int)[:, ends] - np.eye(20, dtype=int)[:, [b]]
        np.testing.assert_array_equal(B.T @ G @ B, 27 * np.eye(3) + 11)
        T = G[PORTS] @ B
        assert (T.sum(axis=1) == 0).all() and (T.sum(axis=0) == 0).all()
        a = T @ B.T @ G.sum(axis=1)
        assert (a % 20 == 0).all()
        result[str(b)] = dict(
            steps=int(steps[b]),
            shape=np.diag(T @ T.T).tolist(),
            clock=(a // 20).tolist(),
        )
    return result


def mismatch(x, s):
    """Distance in max norm to the line of multiples of the positive triple s."""
    return max(
        abs(s[i] * x[j] - s[j] * x[i]) / (s[i] + s[j])
        for i, j in combinations(range(3), 2)
    )


def decode(same, atlas):
    x = [F(t) - F(19, 30) for t in same]
    scores = sorted((mismatch(x, row["shape"]), b) for b, row in atlas.items())
    best, runner = scores[:2]
    if best[0] == runner[0]:
        raise ValueError("Ambiguous direction")
    return best[1], runner[0] - best[0]


def compare(certified):
    atlas = templates()
    assert len(atlas) == 16 and atlas.keys() == certified.keys()
    alpha = 1 - thermal.OMEGA / thermal.D
    c = alpha / (1 - 0.45 * alpha)
    scale = 165 / (2 * thermal.D * thermal.Z)
    margins, errors, port_errors = [], [], []
    for b, row in atlas.items():
        obs = certified[b]["locator"]
        selected, margin = decode(obs["same"], atlas)
        assert selected == b
        margins.append(margin)
        times = [float(y) for y in obs["ticks"]]
        ports = [float(y) for y in obs["same"]]
        pred = [(19 / 3 + c * a / 180) * scale for a in row["clock"]]
        expected = [19 / 30 + c * s / 3600 for s in row["shape"]]
        errors.extend(abs(x - y) for x, y in zip(pred, times, strict=True))
        port_errors.extend(abs(x - y) for x, y in zip(expected, ports, strict=True))
        if int(b) in thermal.SITES:
            P, M, _ = thermal.moments(int(b), "ready")
            np.testing.assert_allclose(P.diagonal(), expected, rtol=0, atol=1e-13)
            np.testing.assert_allclose(M.sum(axis=1), pred, rtol=0, atol=1e-10)

    def gap(key):
        return min(
            max(
                abs(F(x) - F(y))
                for x, y in zip(a["locator"][key], b["locator"][key], strict=True)
            )
            for a, b in combinations(certified.values(), 2)
        )

    assert gap("same") > F("0.00013519") and gap("ticks") > F("0.35357")
    assert min(margins) > F("0.00005914")
    assert max(errors) < 0.0084 and max(port_errors) < 0.00000921
    return dict(
        templates=atlas,
        margin=float(min(margins)),
        port_gap=float(gap("same")),
        tick_gap=float(gap("ticks")),
        clock_error=max(errors),
        port_error=max(port_errors),
    )
