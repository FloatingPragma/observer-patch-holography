"""Cross-check the measured work from charge and loop coordinates."""

import numpy as np

from . import balance, track_work as work


def test_work_on_the_deliveries():
    results = work.run(2)
    all_rows = results["all"]
    assert (all_rows["loops"], all_rows["remaining"]) == (63, 79)
    assert all_rows["closed"]["squared"] == 251
    assert all_rows["continuing"]["squared"] == 1707
    assert all_rows["loss"]["squared"] == 41
    assert abs(all_rows["closed"]["midpoint"]-10.88711) < 1.e-5
    assert abs(all_rows["loss"]["source"]) < .001
    for panel in [all_rows, results["shorter"]]:
        assert panel["continuing"]["source"] > 4*panel["continuing"]["source_se"]
        assert panel["circulation"]["midpoint"] > 9*panel["circulation"]["midpoint_se"]
    short = results["shorter"]["closed"]
    assert abs(short["midpoint"]) < short["midpoint_se"]


def test_circulation_work_from_rings_and_opposite_order():
    key = "L2-7093"
    info, _, _, f, opening, closing, *_ = work.packet(key)
    D = balance.design(info)[0]
    C = balance.loops(info, D)
    # Independent circulation basis, with the redundant last ring removed.
    Q, _ = np.linalg.qr(C[:, :-1])
    assert np.linalg.norm(D @ Q) < 1.e-10
    v = work.Visits(key, reverse=True)
    label = 49
    start = np.array(v.ends[label-2])
    loops, path = work.returns(v, label-1, int(np.flatnonzero(start == 0)[0]), -1)
    actual = work.read(key)
    assert len(loops) == actual["loops"] and len(path) == actual["remaining"]
    mask = np.zeros_like(f)
    for loop in loops:
        pick = np.zeros_like(f)
        for t, e in loop:
            pick[t, e] = 1
        assert np.all(D @ (pick*f).sum(0) == 0)
        mask += pick
    assert np.isclose(np.sum(mask*f*(opening+closing))/12, actual["closed"][1])
    use = slice(label-1, -1)
    j = f[use] @ Q
    source = np.sum(j*(2*opening[use] @ Q+j))/12
    mid = np.sum(j*((opening[use]+closing[use]) @ Q))/12
    np.testing.assert_allclose(actual["circulation"], [source, mid, np.sum(j*j)])
    # With a synthetic longitudinal meter, verify telescoping independently.
    q = np.cumsum(f @ D.T, axis=0)
    field = np.linalg.lstsq(D, q.T, rcond=None)[0].T
    energy = np.sum(field**2, axis=1)/12
    assert np.isclose(actual["cut_price"], energy[-2]-energy[label-2])
    measured = np.sum(f[use]*(field[label-2:-2]+field[use]))/12
    assert np.isclose(measured, actual["cut_price"])
