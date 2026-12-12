"""Independent endpoint, electric, hand and skew-phase checks."""

import cmath
from math import pi, sin

import pytest

from ....electric import ElectricField
from ..coherent_reference.measure import columns
from . import weak_hands as h


@pytest.fixture(scope="module")
def result():
    return h.run()


def inside(x, interval):
    return interval[0] <= x <= interval[1]


def overlap(a, b):
    return max(a[0], b[0]) <= min(a[1], b[1])


def test_reciprocal_currents_and_hands(result):
    edges = [(i, (i+1) % 6) for i in range(6)]+[(i, 6+i) for i in range(6)]
    for name, (r, a, waits) in h.SETTINGS.items():
        end = (5+2*max(r, a))*pi
        assert inside(end, result["reunion"][name])
        for fill in (0, 4):
            pair = result["paths"][name][fill]
            for arm in ("early", "late"):
                report = pair[arm]
                field = ElectricField(edges, dict(zip(edges, (-1, -1, 0, 0, 1, 1, -1, 0, -1, 0, -1, 0),
                                                      strict=True)), faces=[range(6)])
                q = [-3, 0, 0, 0, 0, 0, 1, 0, 1, 0, 1, 0]
                load = [1]+[int(fill == 4)]*5+[1]*6
                age = 0
                counts = [0]*12
                for stamp, j, nx, ny, qx, qy, dx, dy in report["currents"]:
                    assert age <= stamp
                    while age < stamp:
                        field.step()
                        age += 1
                    x, y = edges[j]
                    assert (nx, ny, qx, qy) == (load[x], load[y], q[x], q[y])
                    assert dx == -dy == qy-qx
                    own = {-3: 5, 0: 4*nx, 1: 1}[qx]
                    peer = {-3: 5, 0: 4*ny, 1: 1}[qy]
                    field.apply_term(x, y, h.swap_term(own, peer, field.read(x, y)))
                    q[x], q[y] = q[y], q[x]
                    load[x], load[y] = load[y], load[x]
                    counts[x] += 1
                    counts[y] += 1
                    assert field.divergence() == dict(enumerate(q))
                for _ in range(age, report["records"]):
                    field.step()
                assert report["records"] == 3+waits
                assert report["hands"] == counts
                assert q.index(-3) == 2 and load[2] == 1
                assert report["peak"] == "11/18"
                assert sum(field.read(*edge)**2 for edge in edges) == 7
                assert sum(field.read(*edge) for edge in edges[:6]) == 0
                for index, stock in enumerate((load, q)):
                    finish = sum(n*v for n, v in zip(counts, stock, strict=True))
                    assert finish == report["active"][index]+sum(k[index] for k in report["skew"])
            # The two signed writes of a complete colour exchange are opposite.
            for arm, expected in (("early", 4), ("late", 1)):
                if r:
                    writes = [m[-2] for m in pair[arm]["currents"] if m[1] == 8]
                    assert writes == [expected, -expected]*r
            v, w = pair["early"]["active"], pair["late"]["active"]
            assert [v[i]-w[i] for i in (0, 1)] == [2*(r-a)*(fill == 0), -6*(r-a)]
            assert h.comparison(name, 0)["early"]["hands"] == pair["late"]["hands"]


def test_transfer_phase_as_local_conjugation():
    # A skew payment is a phase on the outgoing local stocks times the
    # conjugate incoming phase. The identity includes every strict collar.
    def turn(site, stock):
        return cmath.exp(-1j*site*(.127*h.N[stock]-.043*h.Q[stock]))

    x, y = .9, 2.4
    for _, i, j, k, l, flux, _, _, twice in columns():
        z = turn(x, k)*turn(y, l)/(turn(x, i)*turn(y, j))
        delta = .127*(h.N[k]-h.N[i])-.043*flux
        assert abs(z-cmath.exp(-1j*(x-y)*delta)) < 1e-14
        assert abs(twice*z) == pytest.approx(abs(twice))
        assert abs(turn(x, k)*turn(x, l)-turn(x, i)*turn(x, j)) < 1e-14
    for name in h.SETTINGS:
        for fill in (h.V, h.U):
            pair = h.comparison(name, fill)
            material = h.phase(pair, price=(.127, -.043))
            assert abs(material-h.phase(pair, fee=(-.127, .043))) < 1e-13
            if name in ("receiver", "recurrence"):
                assert abs(material-h.phase(pair, fee=(-.127, .043), edge=1)) < 1e-13
            if name == "donor":
                assert h.phase(pair, fee=(-.127, .043), edge=1) == 0


def test_two_prices_and_held_inversion(result):
    for case in ("native", "active", "receiver_fee", "all_fees"):
        survey = result[case]
        assert inside(0 if case == "native" else 1/8, survey["load"])
        assert inside(0 if case == "native" else 1/72, survey["charge"])
        assert inside(1/8 if case == "receiver_fee" else 0, survey["difference"]["load"])
        assert inside(1/72 if case == "receiver_fee" else 0, survey["difference"]["charge"])
        for fill in (h.U, h.V):
            assert overlap(survey["balanced"][fill], survey["phases"][fill]["both"])
            for name, prediction in survey["held"][fill].items():
                fail = case == "receiver_fee" and name in ("donor", "both")
                assert overlap(prediction, survey["phases"][fill][name]) != fail
            for k, expected in dict(receiver=1, donor=-2, both=0, recurrence=21).items():
                angle = expected*(-pi/6 if fill == h.V else pi/12)
                assert inside(cmath.phase(cmath.exp(1j*angle)), result["active"]["phases"][fill][k])
    mark = result["marked"]
    with pytest.raises(ValueError, match="No resolved phase"):
        h.contrast(mark, mark)


def test_two_hand_recurrence(result):
    # The extremal eigenphases of the two-hand product differ by twice
    # the small remainder. The equal extremal superposition attains the bound.
    gap = (5-5**.5)/2
    delta = 2*pi*(21*gap-29)
    state_overlap = abs((1+cmath.exp(-2j*delta))/2)
    assert abs((1-state_overlap**2)**.5-sin(delta)) < 1e-13
    assert sin(delta) <= result["hand_limit"] < .1334
    for fill in (h.V, h.U):
        arms = result["active"]["records"][fill]
        change = abs(arms["idle"]["clicks"][1]-arms["recurrence"]["clicks"][1])/h.d.TRIALS
        assert change-2*h.d.RADIUS > (.49999 if fill == h.V else .35354)
    assert h.elapsed(result["hands"], 2, 1)[0] > 6.2831
    assert inside(42*pi, h.elapsed(result["hands"], 2, 21))
