"""Resolve the occupied centre with one selected terminal bit on either release."""

import json
from pathlib import Path

import numpy as np

from ..row_15 import released_order as r

OUT = Path(__file__).with_suffix(".json")
UNIT = 10**8


def menu(charge):
    """Input is the signed charge report at ten seats, in thirds."""
    slots = np.arange(10)
    zero = charge == 0
    left = zero[:, :5].sum(1)
    k = zero.sum(1)
    assert np.isin(k, [2, 3]).all()
    # The candidate fifth occupied seats are 4 and 5, numbered from zero.
    options = np.stack(
        [
            np.stack([charge[:, abs(slots - s) == j].sum(1) for j in range(6)], axis=1)
            for s in (4, 5)
        ],
        axis=1,
    )
    split = (left > 0) & (left < k)
    side = left <= k - left
    ask = (zero & ((slots < 5) == side[:, None])).argmax(1)
    ambiguous = split[:, None] & (options[:, 0] != options[:, 1])
    request = np.where(ambiguous.any(1), ask, -1)
    return options, request, side, left / k, ambiguous


def terminal(charge, vacancy):
    options, request, side, frac, ambiguous = menu(charge)
    row = np.arange(len(request))
    # Only address the selected binary occupancy comparison on split records.
    use = request >= 0
    pick = frac == 1
    pick[use] = vacancy[row[use], request[use]] == side[use]
    shells = options[row, pick.astype(int)] / 3
    uniform = (options[:, 0] + (options[:, 1] - options[:, 0]) * frac[:, None]) / 3
    return shells, uniform, ambiguous


def record(x):
    return np.rint(UNIT * np.asarray(x)).astype(np.int64).tolist()


def panel(c):
    g, x, price = r.apparatus(c)
    words, _, _, cuts = g.data
    charge = np.diff(cuts, prepend=-price, axis=1)
    shells, uniform, ambiguous = terminal(charge, words == 0)
    k = x.shape[1]
    first = np.eye(k)[0]
    arms = np.column_stack([first, 2 / k - first, np.ones(k) / np.sqrt(k)])
    transfers = [g.layer(layer) for layer in r.n.s.LAYERS]
    _, ix = np.unique(charge, axis=0, return_inverse=True)
    ix = ix.reshape(-1)
    # Charge-only bounds without any hypothesis on the hidden rank.
    grouped = shells[ix.argsort()].reshape(-1, k, 6)
    lower, upper = grouped.min(1)[ix], grouped.max(1)[ix]
    records = {}
    for j in range(21):
        if j in (11, 20):
            prob = (abs(x @ arms) ** 2).reshape(-1, 5, 3).sum(1)
            hist = np.stack([np.bincount(ix, weights=v) for v in prob.T])
            assert max(abs(hist[0] - hist[1])) < 1e-12
            assert max(abs(prob[:, 2] @ (shells - uniform))) < 1e-12
            rates = np.stack([(shells[:, 0] == v) @ prob for v in (-1, 0, 1 / 3)])

            def extremes(v):
                op = x.conj().T @ (np.repeat(v, 5)[:, None] * x)
                return np.linalg.eigvalsh(op)[[0, -1]]

            lows = [extremes(v) for v in shells[:, [0, 2, 4]].T]
            blind = [
                [extremes(lo)[0], extremes(hi)[1]]
                for lo, hi in zip(lower.T, upper.T, strict=True)
            ]
            records[str(j)] = dict(
                centre_rates=record(rates.T),
                shells=record(prob.T @ shells),
                charge_only_uniform=record(prob.T @ uniform),
                query_for_centre=record(ambiguous[:, 0] @ prob),
                query_for_profile=record(ambiguous.any(1) @ prob),
                all_rank_bounds_0_2_4=record(lows),
                charge_only_envelope=record(blind),
            )
        if j < 20:
            x = transfers[j % 4] @ x
    return records


def report():
    return dict(
        wiring=r.n.s.wiring(),
        held_left=1557806145,
        unit=UNIT,
        arms=["first", "reflected", "uniform"],
        centre_outcomes=["lower", "zero", "colour"],
        N=panel(4),
        P=panel(5),
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
