"""Independently recover the work operator on each degenerate contact."""

import numpy as np
import pytest

from . import ports, predict, release, replay, switch


@pytest.mark.parametrize("side", [0, 1])
def test_complete_work_operator(side):
    a = ports.prepare(side)[0]
    direct = switch.levels(np.eye(12))
    ops = [switch.levels(u) for u in switch.matchings(a)]
    assert np.linalg.norm(sum(ops)/5-release.generator(side, held=True)[:24, :24]) < 1e-12
    x = np.eye(24)
    e, p = np.linalg.eigh(direct)
    in_high = p[:, 12:] @ p[:, 12:].conj().T
    for op in ops:
        price, q = np.linalg.eigh(op)
        assert np.linalg.norm(price-e) < 1e-12
        out_high = q[:, 12:] @ q[:, 12:].conj().T
        # Coherent k=1, j=1 and the two k=2 results, with an untouched reference.
        keep = out_high/np.sqrt(2)
        last = in_high/np.sqrt(2)
        tally = 2*(e[-1]-e[0])*(keep.conj().T @ keep-last.conj().T @ last)
        assert np.linalg.norm(tally-(op-direct)) < 1e-11
        rates = switch.meter(direct, op, x/np.sqrt(24))
        assert np.linalg.norm(rates.sum(axis=0)-[.25, .5, .25]) < 1e-12
    with pytest.raises(ValueError):
        switch.meter(direct, sum(ops)/5, x)


def test_tally_loss_and_phase():
    target = predict.forecast()
    report = switch.sample(target)
    for r, t in zip(report["rows"], target["rows"], strict=True):
        assert (r["load"], r["side"]) == (t["load"], t["side"])
        assert replay.intersects(r["signed"], t["switch"])
        assert not replay.intersects(r["signed"], r["loss"])
        assert replay.intersects(r["price"], target["price"])
        p = np.array(r["shifted"])
        gap = np.ptp(np.linalg.eigvalsh(switch.levels(np.eye(12))))
        wrong = 2*(p[1, 1]-p[:, 2].sum())*gap
        assert abs(wrong-sum(r["signed"])/2) > 1e-4
