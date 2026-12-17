"""Independent amplitude check and controls for the first return comparison."""

import numpy as np
from flint import acb, acb_mat, arb, ctx

from . import dial_return as dr


def operators():
    # In each location fibre the electric price is constant. A legal
    # exchange permutes all twenty assignments of the neutral labels.
    _, s, _, labels = dr.w.apparatus()
    pos = (labels == 1).argmax(axis=1)
    costs = (np.array(s.fluxes) ** 2).sum(axis=1)
    reps = [np.flatnonzero(pos == i)[0] for i in range(7)]
    assert np.array_equal(costs, costs[reps][pos])
    for layer in s.layers:
        M = acb_mat(7, 7)
        for i, r in enumerate(reps):
            M[i, i] = acb(0, -arb(int(costs[r])) / 108)
            for g in layer:
                j = int(pos[s.swaps[g][r]])
                assert all(pos[s.swaps[g][a]] == j for a in np.flatnonzero(pos == i))
                M[i, i] -= acb(0, arb.pi() / 4)
                M[i, j] += acb(0, arb.pi() / 4)
        yield M.exp()


def test_rates():
    q = dr.read("dial_return")
    data = q["inputs"]
    rebuilt = dr.rates(dr.read("cell_clock"))
    assert rebuilt["unit"] == data["unit"] and rebuilt["start"] == data["start"]
    np.testing.assert_allclose(rebuilt["joint"], data["joint"], rtol=0, atol=2)
    for observed, saved in zip(rebuilt["stops"], data["stops"], strict=True):
        assert observed["tags"] == saved["tags"]
        for reading in ("initial", "quiet", "ask"):
            np.testing.assert_allclose(
                observed[reading], saved[reading], rtol=0, atol=2
            )
    with ctx.workprec(140):
        a, b, c = operators()
        u = c * b * a
        p = [u**i for i in range(24)]

        def check(s, x):
            assert abs(x - arb(s) / data["unit"]) < arb("3e-12")

        for k, table in enumerate(data["joint"]):
            for i, j in np.ndindex(7, 7):
                check(table[i][j], abs(p[19][i, 6] * p[k][j, i]) ** 2)
        for row in data["stops"]:
            s, m, n = row["tags"]
            for i, j in np.ndindex(7, 7):
                den = abs(p[s][i, 6]) ** 2
                full = p[n - s][i, i]
                via = p[n - m][i, j] * p[m - s][j, i]
                check(row["initial"][i], den)
                check(row["quiet"][i], den * abs(full) ** 2)
                check(row["ask"][i][j], den * (abs(via) ** 2 + abs(full - via) ** 2))


def test_influence():
    r = dr.read("dial_return")
    table = dr.decode(r["inputs"])
    assert table == r["results"]
    assert set(map(abs, r["triangles"])) == {1}
    assert table["rate_error"] < 1.2e-9
    assert table["return_margins"][0] == 0 and table["return_margins"][1] > 4e-5
    assert table["leg_margins"][0] == 0 and table["leg_margins"][1] > 0.015
    first = np.array(table["first"])
    assert np.array_equal(first + first.T, np.array(table["roundtrip"]))
    # Independent exact support bound. Activate all edges of each layer
    # simultaneously. Vertex 0 is the seventh holder in the registration.
    for i in range(7):
        reached = {i + 1}
        for lag in range(1, 4):
            for layer in r["source"]["layers"]:
                old = reached.copy()
                for x, y in layer:
                    pair = {x or 7, y or 7}
                    if pair & old:
                        reached.update(pair)
            assert reached == {k + 1 for k in range(7) if first[i, k] <= lag}
    arrival = first[1, 4]
    assert arrival == first[4, 1] == 2
    control = dr.placement()
    assert control["max_commutator_entry"][-1] == 0
    z = np.array(control["change_after_layer"])
    expected = np.zeros(13)
    expected[4:7] = 0.0545253574289894
    np.testing.assert_allclose(z, expected, rtol=0, atol=1e-12)


def test_bins_and_alternatives():
    q = dr.read("dial_return")
    h = np.array(q["results"]["first"])
    e = np.array(q["results"]["roundtrip"])
    assert dr.nonnegative(dr.calibration(), h, e) == q["bins"]
    assert q["bins"]["wait_floor"] > 0.28349605
    assert q["tight"]["wait"] - q["bins"]["wait_floor"] < 8.1e-7
    assert min(x["wait_floor"] for x in dr.raw_bound()) > 0.28334
    for key in ("signed", "tight", "extra_wait", "wide"):
        v = q[key]
        a, b = np.array(v["send"]), np.array(v["receive"])
        assert ((a + b).min() < 0) == (key == "signed")
        leg = dr.calibration() * v["time_per_length"] + a[:, None] + b[None, :]
        for raw, obs in [(leg, h), (leg + leg.T + v["wait"], e)]:
            delta = (obs - raw)[dr.OFF]
            assert delta.min() > -1e-12
            assert delta.max() < (
                q["bins"]["width_floor"] + 2e-8 if key == "wide" else 1
            )
    assert min(q["extra_wait"]["return_slack"]) > 0.02
