"""Reprice active and held links, then use the original protected port instrument."""

import numpy as np
from scipy.linalg import expm

from ... import cell, delivery
from ...dynamics import RATE as G, PHASE_DENOMINATOR as DEN
from ..free_records.box import cli
from .nine import MIRROR


def travel(price):
    q = np.r_[0, cell.Q]

    def cost(w):
        a = np.cumsum(q[list(w)])
        b = np.cumsum(q[MIRROR[list(w)]])
        if price == "electric":
            return (a @ a) / DEN
        if price == "mean":
            return (a @ a + b @ b) / (2 * DEN)
        if price == "residue":
            ranks = np.arange(1, len(w) + 1) % 5
            z = np.minimum(ranks, 5 - ranks)
            return (z @ z) / DEN
        raise ValueError("unknown price")

    cols = []
    for j in cell.LABELS:
        peers, _ = cell.reference(j)
        phase = np.exp(-2j * cost((j,) + peers[:-1]))
        h = G * np.array([[1, -1], [-1, 1]]) + np.diag([0, cost((j,))])
        cols.append(phase * expm(-2j * h)[:, 0])
    return np.asarray(cols).T


def read(mounted=False):
    charts, trials = delivery.operator_state_tables()
    blades = np.array([np.asarray(b, complex) for _, b in cell.probe_blades()])
    raw = trials @ np.asarray(charts)[:, None]
    arms = raw, np.asarray(charts).conj().transpose(0, 2, 1)[:, None] @ raw
    expected = delivery.parent()
    results = {}
    for price in ("electric", "mean", "residue"):
        stay, arrive = travel(price)
        p = float(min(abs(arrive) ** 2))
        filt = np.sqrt(p) / arrive
        assert max(abs(filt)) <= 1 + 1e-12
        filtered = np.stack(
            [delivery.detect(t, filt * arrive, blades) for t in arms], axis=-1
        )
        np.testing.assert_allclose(filtered, p * expected, atol=5e-12, rtol=0)
        at_30 = np.stack(
            [delivery.detect(t[delivery.CHART], arrive, blades) for t in arms], axis=-1
        )
        rank = delivery.strengths(filtered[delivery.CHART])["rank"]
        bare = delivery.strengths(at_30)["rank"]
        results[price] = dict(
            arrive=(abs(arrive) ** 2).tolist(),
            success=p,
            failure=float(np.mean(abs(stay) ** 2)),
            refused=float(np.mean(abs(arrive) ** 2 - p)),
            checked=filtered.size,
            filtered_rank=rank,
            bare_rank=bare,
        )
    return dict(table=delivery.TABLE_HASH, cases=results)


if __name__ == "__main__":
    cli(read, __file__)
