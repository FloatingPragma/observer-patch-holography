"""Two free-lag returns versus a wide terminal spacing and switch-price budget."""

import json
from pathlib import Path

from flint import acb, arb, ctx
import numpy as np
from scipy.sparse import csr_matrix, diags

from . import fragment_flight as flight
from . import fringe_gap as fg

OUT = Path(__file__).with_suffix(".json")
LAG = 97
SITES = (fg.launch.CLOSE, fg.launch.SHIFT)
PRICE = np.array([4, -3])
GUARD = 50
GAP = 100
WINDOW = 3
CROP = 42
RADIUS = 35


def matrix(phase, layer):
    """One sparse update for both signs. Apply the commuting odd phase last."""
    odd, blocks, edges = layer
    op = diags(phase, format="csr")
    for u, v, a, b, c, d in blocks:
        values = np.concatenate([a.ravel() - 1, b.ravel(), c.ravel(), d.ravel() - 1])
        rows, cols = np.concatenate([u, u, v, v]), np.concatenate([u, v, u, v])
        op = op + op @ csr_matrix((values, (rows, cols)), shape=op.shape)
    op.eliminate_zeros()
    assert np.max(np.diff(op.indptr)) <= 8
    edge = np.unique(np.hstack(edges)) if edges else np.array([], int)
    return op, odd, edge


def exit_error(fw, bw):
    """Endpoint error for restricted vectors, one row per continuing write."""
    out = fw + 1e-7
    back = bw[::-1] + 1e-7
    paired = out * (np.cumsum(back[::-1], axis=0)[::-1] - back)
    return np.sum(2 * out * back + 4 * paired, axis=0) + 1e-6


def compact(slots):
    pos, r, phase, layers = flight.prepare(221 - RADIUS, 221 + RADIUS, slots)
    assert np.max(abs(r)) <= 1800
    for price in np.unique(r):
        assert (
            abs(
                acb(0, -arb(int(price)) / 108).exp()
                - acb(complex(np.exp(-1j * price / 108)))
            )
            < 1e-13
        )
    ops = [matrix(phase, layer) for layer in layers]
    starts = [np.flatnonzero(np.all(pos == site, axis=1))[1] for site in SITES]
    assert np.array_equal(r[starts], PRICE)
    indices = np.tile(starts, 2)
    init = np.zeros((len(pos), 4), complex)
    init[indices, np.arange(4)] = 1

    def evolve(backwards):
        x = init.copy()
        touched = np.zeros((2 * LAG * 7, 4))
        moments = []
        for i in range(len(touched)):
            op, odd, edge = ops[(-i - 1 if backwards else i) % 7]
            if len(edge):
                touched[i] = np.linalg.norm(x[edge], axis=0)
            x = op @ x
            x[odd, 2:] *= -1j
            if (i + 1) % (7 * LAG) == 0:
                correction = np.exp(1j * r[indices] * (i + 1) / 108) / 1j ** (
                    (i + 1) // 7
                )
                moments.append((correction * x[indices, np.arange(4)]).real)
        return touched, moments

    fw, moments = evolve(False)
    # Each matching is complex symmetric. Propagate conjugated adjoint inputs.
    bw, _ = evolve(True)
    errors = [exit_error(fw[:n], bw[:n]) for n in [7 * LAG, 14 * LAG]]
    scores, err = np.array(moments), np.array(errors)
    assert np.min(scores[0] - err[0]) > 0
    assert max(0.34 + 0.48 * (scores[0] + err[0]) + 0.18 * (scores[1] + err[1])) < 0.376
    return dict(
        real_moments=scores.round(7).tolist(),
        allowances=(err + 0.000001).round(7).tolist(),
    )


def returns(rate, slots):
    # At each sweep start bound the discarded stripe on all guarded inputs.
    u = fg.one(int(rate), slots)
    accepted = np.arange(GUARD, fg.WIDTH - GUARD)
    v = np.eye(fg.WIDTH, dtype=complex)[:, accepted]
    tail = abs(np.arange(fg.WIDTH)[:, None] - accepted[None, :]) > CROP
    cost = 0.0
    sweep = csr_matrix(u)
    assert max(np.diff(sweep.indptr)) <= 15
    for _ in range(LAG):
        cost += np.linalg.norm(v[tail])
        v = sweep @ v
    return v[accepted], float(cost)


def wide(price, modes):
    sites = fg.layouts(price, WINDOW)
    valid = (
        (np.diff(sites, axis=1).min(axis=1) >= GAP)
        & (sites[:, 0] >= fg.LOW + GUARD)
        & (sites[:, 2] <= fg.HIGH - GUARD)
    )
    sites = sites[valid] - (fg.LOW + GUARD)
    assert 0 < len(sites) < 2500
    factor = fg.rounded(acb(0, arb(price) * 7 * LAG / 108).exp()) / 1j**LAG
    floor = 1.0
    # Row-sum lower bound on the Hermitian part of the compression.
    for lo in range(0, len(sites), 64):
        hi = min(lo + 64, len(sites))
        a = np.full((hi - lo, len(sites)), factor)
        b = a.copy()
        for x, u in zip(sites.T, modes, strict=True):
            a *= u[x[lo:hi, None], x[None, :]]
            b *= u[x[None, :], x[lo:hi, None]]
        h = (a + b.conj()) / 2
        floor = min(floor, min(2 * np.diag(h, k=lo).real - np.sum(abs(h), axis=1)))
    assert floor > 0.985
    return dict(count=len(sites), row_floor=round(float(floor), 7))


def read():
    _, slots, manifest = fg.launch.work_order.chart()
    with ctx.workdps(50):
        wide_results = []
        for offset in range(7):
            modes, errors = zip(
                *(returns(rate, (slots - offset) % 7) for rate in fg.RATES), strict=True
            )
            assert sum(errors) + 0.00001 < 0.002
            wide_results.append(
                dict(
                    offset=offset,
                    tails=np.array(errors).round(8).tolist(),
                    wide=[wide(int(price), modes) for price in PRICE],
                )
            )
        return dict(
            manifest=manifest,
            lag=LAG,
            min_spacing=GAP,
            guard=GUARD,
            rung_window=WINDOW,
            offsets=wide_results,
            compact=compact(slots),
            probability_upper=0.48,
        )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
