"""Independent raw-slot and spectral tests of blank work and arrival readings."""

from itertools import permutations
from math import sqrt

import numpy as np
from scipy.sparse.linalg import eigsh, expm_multiply

from . import weak_ground as g


def test_replay():
    row = g.run()
    assert row["source"]["manifest_sha256"] == (
        "c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac")
    assert row["vacancy"] == [3, 0, 0] and row["phase_lower"] == .5
    p, e = g.work()
    assert 0.34504 < p < 0.34505
    for name, value in e.items():
        a, b = row["work"][name]["bound"]
        assert a < value < b
    for name, (a, b) in row["balance"].items():
        assert a < p*e[name]+(1-p)*e["blocked"]-e["ground"] < b
    for suffix in ("", "_arrival"):
        bounds = [row["balance"][key+suffix] for key in ("rotate", "plain", "phase")]
        assert bounds[0][1] < bounds[1][0] and bounds[1][1] < bounds[2][0]
    assert row["standard"]["price"][0] < 1 < row["standard"]["price"][1]
    for sector, energy in ((40, 4.46974667552), (33, 4.97578375562)):
        block = row["blocks"][sector]
        for key, gain in (("clock", 1), ("half_clock", .5)):
            a, b = block[key]["price"]
            assert a < energy*gain < b and b-a < .002
        for key, records in block["lines"].items():
            _, rates = g.signal(g.stages()[key], sector)
            for record, rate in zip(records, rates, strict=True):
                assert record["rate"][0] <= rate <= record["rate"][1]
                if record["passed"]:
                    assert record["price"][0] < energy < record["price"][1]
                else:
                    assert (key, sector) == ("plain", 40)
        assert block["lines"]["rotate"][1]["rate"][0] > 4e-8
        assert block["spin"]["score"][0] > 2.45
        for key in ("spin", "marked", "half"):
            rec = block[key]
            assert np.sum(rec["signs"]) == rec["accepted"] <= rec["sent"] <= rec["clear"] <= g.TRIALS
            if key != "spin":
                assert max(abs(x) for x in rec["score"]) < 1.5


def test_labelled_preparation_and_native_work():
    # Keep red, green, blue and D individually labelled. No signed slot
    # exchange occurs in this calculation.
    words = np.array(list(permutations(range(12), 4)))
    rgb, d = words[:, :3], words[:, 3]
    adj = g.c.angular.w.ob.marker.geometry()[0]
    _, u = np.linalg.eigh(adj)
    frame = np.column_stack([np.ones(12), (u[:, 8:11]@u[:, 8:11].T)[:, g.rail.PORTS]])
    blank = np.linalg.det(frame[rgb])
    blank /= np.linalg.norm(blank)
    clear = blank*(~np.isin(words, g.rail.PORTS).any(axis=1))
    address = 12**np.arange(4)
    table = np.full(12**4, -1)
    table[words@address] = np.arange(len(words))

    def moved(i, j):
        p = np.arange(12)
        p[i], p[j] = j, i
        return table[p[words]@address]

    # Direct real rotations of the raw D/colour amplitudes. Keep the
    # identity of the colour as well as both D orientations coherent.
    rotated = clear.copy()
    for i, j in g.PAIRS:
        x = np.flatnonzero((d == i) & np.any(rgb == j, axis=1))
        y = moved(i, j)[x]
        rotated[x] = (1599*clear[x]-80*clear[y])/1601
        rotated[y] = (80*clear[x]+1599*clear[y])/1601
    i, j, k = rgb.T
    sign = np.sign((i-j)*(j-k)*(k-i))
    rank = g.c.INDEX[np.column_stack((np.sort(rgb, axis=1), d))@address]
    stages = g.stages()
    for name, raw in (("ground", blank), ("plain", clear), ("blocked", blank-clear),
                      ("phase", clear*(1-2*np.isin(d, [2, 6]))), ("rotate", rotated)):
        np.testing.assert_allclose(raw, sign*stages[name][rank]/sqrt(6), atol=1e-14)
        total = sum(np.linalg.norm(raw-raw[moved(i, j)])**2/4 for i, j in g.c.angular.CELL_SEAMS)
        assert abs(total/(raw@raw)-g.price(stages[name], g.c.chamber()[0]/2)) < 1e-12
    for name, shifted in (("plain", False), ("phase", True)):
        a, b = np.split(g.inv.source(shifted), 2, axis=1)
        np.testing.assert_allclose(g.insert(stages[name]), (a+sqrt(5)*b)/(3*sqrt(3840)), atol=1e-14)


def test_diagonal_meter_and_vacancy_limits():
    k = g.c.chamber()[0]/2
    for mask, threshold in ((g.FREE, 3.98), (~g.FREE, 3.55)):
        sub = k[mask][:, mask]
        initial = np.arange(1, sub.shape[0]+1, dtype=float)
        least = eigsh(sub, k=1, which="SA", return_eigenvectors=False, v0=initial)[0]
        assert least > threshold
    s = g.stages()
    p, e = g.work()
    assert abs(p*(e["plain"]-e["ground"])-(1-p)*(e["blocked"]-e["ground"])) < 1e-12
    v = s["plain"]
    live = v != 0
    lap = k[live][:, live].toarray()-np.diag((k@v)[live]/v[live])
    values = np.linalg.eigvalsh(lap)
    assert abs(values[0]) < 1e-12 and .591 < values[1] < .592
    # Leave a copy of the D phase flag in a private meter.
    w = s["phase"]
    a, b = (v+w)/2, (v-w)/2
    private = a@(k@a)+b@(k@b)
    assert abs(private-p*(e["plain"]+e["phase"])/2) < 1e-12
    assert abs(p*(e["phase"]-e["plain"])-.4805283177) < 1e-9
    assert e["first"] > e["partial"] > e["plain"] > e["rotate"]
    for key in ("phase", "rotate"):
        assert abs((e[key+"_arrival"]-e[key])-(e["plain_arrival"]-e["plain"])) < 1e-12


def test_stationary_calibration():
    # Direct time evolution of both rotated-bank projections on all placements.
    k, subspaces = g.operators()
    for sector, q in subspaces.items():
        m, rates = g.signal(g.stages()["rotate"], sector)
        panel = q@m@g.HAD
        evolved = expm_multiply(-.25j*k, panel)
        np.testing.assert_allclose(panel.T@panel, np.diag(rates), atol=1e-13)
        read = 4*np.arccos(np.diag(panel.T@evolved).real/rates)
        expected = 4.46974667552 if sector == 40 else 4.97578375562
        np.testing.assert_allclose(read, expected, atol=1e-9, rtol=0)
