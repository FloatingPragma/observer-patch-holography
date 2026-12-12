"""Audit charge backing, nonzero passage and the joint clock without a price gate."""

from math import log, sqrt

import numpy as np
from scipy.sparse.linalg import expm_multiply

from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import weak_settlement as m

r, f = m.r, m.f


def test_three_active_edges_and_two_stationary_hands():
    assert len(m.KEEP) == 179400 and len(m.supports()) == 5
    assert np.array_equal(m.KEEP[m.SRC], r.SRC)
    assert np.array_equal(m.KEEP[m.DST], r.DST)
    assert np.all(m.FIELDS[m.SRC] == [-1.5, -3, -4.5])
    assert np.all(m.FIELDS[m.DST] == [1.5, -3, -4.5])
    # Before issuance A holds D and H holds eleven D. Include the Y' return.
    for ah, n in [(1.5, 11), (-1.5, 10)]:
        assert -31.5-ah == -3*n
        assert -1.5-3+ah == -3*(12-n)
    ab, az, by = m.FIELDS.T
    div = np.column_stack((ab+az-1.5, -ab+by, -az, -by+1.5))
    counts = np.column_stack([np.isin(r.WORDS[m.KEEP, 1:], f.CELLS[j]).sum(axis=1)
                              for j in (0, 1, 4, 5)])
    assert np.array_equal(div, [0, 0, 3, 6]-3*counts)
    rate, initial = m.launch()
    assert abs(rate-1/1152) < 1e-16 and np.count_nonzero(initial) == 12
    h = m.generator()
    assert (h != h.T).nnz == 0
    np.testing.assert_allclose(h@np.ones(len(initial)), m.PRICE)
    assert np.max(abs(h).sum(axis=1)) < 28


def test_transfer_and_complement_exact():
    h, c, z = (x.astype(np.int64) for x in f.w.chamber())
    lower = z@(10*c+162*(10*c-h@c)) % 1009
    sharp = f.threshold.z.three_sharp().astype(np.int64)
    assert (lower[:, 1]@sharp) % 1009 == 171
    h16 = (16*m.generator()).astype(np.int64)
    assert (16*m.generator() != h16).nnz == 0
    v = np.zeros(len(m.KEEP), dtype=np.int64)
    v[m.SRC] = sharp[:, None]
    for _ in range(11):
        v = (h16@v) % 1009
    assert lower[:, 1]@v[m.DST].sum(axis=1) % 1009 == 758
    # Charge conjugation exchanges zero and one on every bare slot.
    labels = np.array(r.electric.LABELS)
    q = np.array(r.electric.CHARGE_THIRDS)[labels]
    assert np.array_equal(q+q[::-1], -3*np.ones(4))


def test_joint_clock_by_direct_evolution():
    h = f.threshold.generator()
    _, four, quartet = m.s.chamber()
    selected = []
    for z in m.endpoints():
        u = four@z
        u -= quartet@u
        selected.append(u/np.linalg.norm(u))
    for gain in ((1, 0), (0, 1), (1, 1), (1, .5)):
        prices, weights = m.joint(gain)
        for t in (1/16, 13.25):
            direct = np.prod([np.vdot(q, expm_multiply((-1j*t*g)*h, q))
                              for q, g in zip(selected, gain, strict=True)])
            assert abs(direct-weights@np.exp(-1j*t*prices)) < 1e-11


def test_four_price_banks_and_all_switching_costs():
    data = m.run()
    k = 5-sqrt(10)/2
    for name, gain in (("B", 1), ("H", 1), ("both", 2), ("half_H", 1.5)):
        row = data["rows"][name]
        assert sum(row["stages"]) == m.TRIALS
        lo, hi = row["price"]
        assert lo < gain*k < hi
        if name != "half_H":
            assert hi < (gain-1)*k+800/233
        assert row["floor"] > .0001
    assert data["half_pair"][0] < k < data["half_pair"][1]
    count = data["marked"]["stages"][-1]
    assert data["marked"]["maximum"]/count < 2*sqrt(log(128*m.s.N/.01)/(2*count))
    launch, out = m.launch()[1], m.flight()
    generator = m.generator()
    np.testing.assert_allclose(np.linalg.norm(out), 1, atol=1e-11, rtol=0)
    # Strip the bridge terms from the full simultaneous expectation.
    rows, cols = map(np.concatenate, zip(*(r.swap(*e) for e in f.p.CENTRE), strict=True))
    for z, record in zip([launch, out], data["switching"], strict=True):
        full = np.zeros(len(r.WORDS), dtype=z.dtype)
        full[m.KEEP] = z
        energy = np.vdot(z, generator@z).real
        assert abs(energy-113/12) < 1e-10
        field = abs(z)**2@m.PRICE
        internal = np.linalg.norm(full[rows]-full[cols])**2/4
        assert record["work"][0] <= energy-field-internal <= record["work"][1]
        assert record["field"][0] <= field <= record["field"][1]
