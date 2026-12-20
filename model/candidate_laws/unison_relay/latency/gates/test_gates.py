"""Check every prepared sign and compare clock readings without the reduced inverse."""

import json
import numpy as np
import pytest
from flint import acb, arb, ctx
from ....chime import ports
from ....unison_loom import reader
from ....unison_reply import front
from ... import trace
from ...elapsed import ordinary
from ..split.intervals import SHORTER
from . import inverse, runs


def saved(name):
    return json.loads((runs.HERE / name).read_bytes())


@pytest.fixture(scope="module")
def deliveries():
    data, samples = runs.brackets(False)
    more, last = runs.brackets(True)
    assert set(data) == set(runs.ALL[:-1]) and set(more) == {"111"}
    return {**data, **more}, {**samples, **last}


def test_frozen_forecast():
    # The held reader verifies the training forecast before touching held data.
    check = inverse.report(True)
    assert check == saved("check.json") and check["matches"]
    before = saved("forecast.json")
    assert "111" not in before["data"] and "second" not in before
    for lo_hi, p, nominal in zip(
        check["data"]["111"], before["thresholds"], before["nominal"], strict=True
    ):
        assert p[0] < lo_hi[0] < nominal[0] <= nominal[1] < lo_hi[1] < p[1]
    for key, minimum, maximum in (
        ("first", 1.999354, 0.000643),
        ("second", 1.999798, 0.000201),
    ):
        row = check[key]
        assert minimum < row["timing"]["x_min"] < row["timing"]["x_max"] == 2
        assert row["timing"]["y_max"] < maximum
        assert all(a > 0 or b < 0 for a, b in row["shift"])


def test_individual_signs(deliveries):
    # Forecast all signs from the opening records. Neither meter closes,
    # the terminal draw nor the observed signs are inputs to this reader.
    data, samples = deliveries
    nominal = {}
    for s, (i, t, h) in samples.items():
        blind = i, {k: t[k] for k in ("lo", "hi", "lab")}, np.zeros_like(h)
        for j, (lo, hi) in enumerate(data[s]):
            p = trace.probabilities(blind, j, origin=5)[2, 10]
            assert lo < p < hi
            nominal[s, j] = p
        # Reversing the quarter turn changes the sine quadrature only.
        neg = trace.probabilities(blind, -1, origin=5)[2, 10]
        assert abs(neg - nominal[s, 1]) > 0.001
        assert abs(neg - (nominal[s, 0] + nominal[s, 2] - nominal[s, 1])) < 1e-13
    count = 0
    for book, archive in (runs.TRAIN, runs.HELD):
        cases = json.loads(book.read_bytes())["cases"]
        with np.load(archive, allow_pickle=False) as f:
            for key, row in cases.items():
                s, phase, depth = key.split("-")
                p = nominal[s, int(phase)]
                assert row["writes"] == 3
                assert [v["receiver"] for v in row["seals"]] == list(range(20))
                assert len({v["active_sha256"] for v in row["seals"]}) == 1
                assert row["uniform"] * 2 ** int(depth) % 2 == 1
                h = f[key + "_hand"]
                assert h[0, 19] == h[1, 5] == 0
                assert h[2, 10] == (1 if row["uniform"] < p else -1)
                count += 1
    assert count == 624


def operators(arm):
    """Use the reciprocal contact words and independent full link drift."""
    info, tape, _ = arm
    mesh = reader.layout(info)
    w = front._words(info)
    route = [
        [(5, 19, 68, 52)],
        [(19, 5, 68, 52), (5, 1, 70, 50), (5, 15, 70, 50)],
        [(5, 15, 68, 52), (15, 10, 58, 22), (10, 11, 40, 40), (10, 14, 40, 40)],
    ]
    assert info["initial_loads"][5] == 2
    location, out = 5, []
    for k, visits in enumerate(route):
        lab = tape["lab"][k].tolist()
        turns = np.array(
            [
                ports.pulse(int(p), (lo - hi) / np.sqrt(12))
                for p, lo, hi in zip(
                    mesh.port, tape["lo"][k], tape["hi"][k], strict=True
                )
            ]
        )
        if k == 0:
            links = turns.copy()
            electric = np.zeros_like(links)
        gates = []
        j = 0
        for home, peer, left, right in visits:
            assert location == home and lab[home][j] == peer
            other = lab[peer].index(home)
            assert (w[k, home, j], w[k, peer, other]) == (left, right)
            e = mesh.pair.tolist().index(sorted((home, peer)))
            gate = turns[e] if home < peer else turns[e].conj().T
            if left // 27 != left // 3 % 3:
                gate = (links[e] if home < peer else links[e].conj().T) @ gate
                location, j = peer, other
            gates.append(gate)
            j += 1
        assert j == 3 and location == (19, 5, 10)[k]
        out.append(gates)
        if k < 2:
            gain = []
            for a, b in mesh.pair:
                code = w[k, a, lab[a].index(b)]
                gain.append(code // 3 % 3 - code // 27)
            electric += (
                np.array(gain)[:, None, None] * reader.Y
                - reader.H * reader.loops_and_gradient(mesh, links)[1]
            )
            links = links @ reader.drift(electric)
    return out


def clock(gates, times):
    m = np.eye(5)
    for row, intervals in zip(gates, times, strict=True):
        m = ordinary.step(intervals[0]) @ m
        for gate, dt in zip(row, intervals[1:], strict=True):
            m = ordinary.step(dt) @ gate @ m
    return m


def ratio(a, c):
    return (a["11" + c] - a["10" + c]) / (a["01" + c] - a["00" + c])


def test_shorter_alternative_and_suffix_control(deliveries):
    data, samples = deliveries
    short = [list(map(float, row)) for row in SHORTER]
    assert sum(short[0]) + sum(short[1]) == pytest.approx(1.88930501)
    # X ends at the return to 5. The second close is later.
    assert sum(short[0]) + short[1][0] == pytest.approx(0.974652504)
    assert short[1][1] == 0.03
    nominal = [[1, 0], [1, 0, 0, 0], [1, 0, 0, 0, 0]]
    projected, altered, moved = {}, {}, {}
    for s, arm in samples.items():
        gates = operators(arm)
        ref = clock(gates, nominal)
        alt = clock(gates, short)
        for j, (lo, hi) in enumerate(data[s]):
            value = abs(ref[0, 0] + 1j**j * ref[3, 3]) ** 2 / 4
            assert lo < value < hi
            q = abs(alt[0, 0] + 1j**j * alt[3, 3]) ** 2 / 4
            if s == "000":
                assert lo < q < hi
            else:
                assert abs(value - q) > 0.003
        # Let later durations depend on C only, keeping X and Y nominal.
        changed = [[1, 0], [1, 0, 0, 0], [0.3, 0.3, 0.2, 0.1, 0]]
        tail = clock(gates, nominal if s[2] == "0" else changed)
        projected[s] = tail[0, 0] * (tail[3, 3] / ref[3, 3]).conjugate()
        altered[s] = alt[0, 0] * (alt[3, 3] / ref[3, 3]).conjugate()
        # Move 0.01 from before arrival to after it without changing the total.
        early = clock(gates, [[1, 0], [0.99, 0.01, 0, 0], [1, 0, 0, 0, 0]])
        moved[s] = early[0, 0] * (early[3, 3] / ref[3, 3]).conjugate()
    assert abs(ratio(projected, "0") - ratio(projected, "1")) < 1e-12
    assert abs(ratio(altered, "0") - ratio(altered, "1")) < 1e-12
    for c, key in zip("01", ("first", "second"), strict=True):
        z = ratio(projected, c)
        r, i = saved("check.json")[key]["ratio"]
        assert r[0] < z.real < r[1] and i[0] < z.imag < i[1]
        assert abs(z - ratio(altered, c)) > 0.001
        u = ratio(moved, c)
        assert not (r[0] <= u.real <= r[1] and i[0] <= u.imag <= i[1])


def test_arrival_without_an_upper_time_budget(deliveries):
    """A second elimination, covering the whole phase circle for both times."""
    data, samples = deliveries

    def sections(lo, hi):
        # Start at exact outward dyadic endpoints. The closed boxes share faces.
        x = [arb(lo) + k * (arb(hi) - arb(lo)) / 16 for k in range(17)]
        return [a.union(b) for a, b in zip(x, x[1:])]

    with ctx.workprec(160):
        factors, doublet, _ = inverse.setup(samples)
        q = {
            s: (inverse.read(bracket) / doublet[s]).conjugate()
            for s, bracket in data.items()
        }
        for key, lower, upper in (
            ("0", "1.99944", "2.00050"),
            ("1", "1.99983", "2.00019"),
        ):
            assert abs(q["01" + key] - q["00" + key]) > 0
            re, im = inverse.limits(ratio(q, key))
            for x in sections(*re):
                for y in sections(*im):
                    # a + b*u + c*v + d*u*v = 0. Eliminate v by |v|=1.
                    # Hence Re(z*u)=h. This condition is necessary even
                    # if c+d*u vanishes, so no clock branch can be lost.
                    a, b, c, d = [
                        v - acb(x, y) * u for u, v in zip(*factors, strict=True)
                    ]
                    z = a.conjugate() * b - c.conjugate() * d
                    h = (abs(c) ** 2 + abs(d) ** 2 - abs(a) ** 2 - abs(b) ** 2) / 2
                    disc = abs(z) ** 2 - h**2
                    assert disc > 0 and abs(z) > 0
                    for sign in (-1, 1):
                        u = acb(h, sign * disc.sqrt()) / z
                        # The principal X is positive on both branches.
                        # Every nonnegative alternative adds 12*k, k>=0.
                        arrival = -6 * u.arg() / arb.pi()
                        if sign == 1:
                            assert arb(lower) < arrival < arb(upper)
                        else:
                            assert arb("2.1246") < arrival < arb("2.1258")
