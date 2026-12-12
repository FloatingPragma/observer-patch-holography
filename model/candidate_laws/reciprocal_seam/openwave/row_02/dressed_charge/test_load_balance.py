"""Cross-check the small balance against the electric stepper and a full control."""

from itertools import product

import numpy as np
import pytest

from model.candidate_laws.reciprocal_seam.electric import CHARGE_THIRDS, ElectricField, swap_term
from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import load_balance as s


@pytest.mark.parametrize("layout", [s.MATCH, s.CONTROL])
@pytest.mark.parametrize("depth", range(5))
def test_complete_routes(layout, depth):
    blank, routes = s.prepare(layout, depth)
    rows = s.comparison(layout, depth)
    # Ground independent cumulative sums at the two free ends.
    line = s.B[::-1]+s.A
    edges = tuple(zip(line, line[1:]))
    f = np.cumsum([CHARGE_THIRDS[blank[x]] for x in line])[:-1]
    even = layout == s.MATCH
    base = (18, 11, 0) if even else (12, 8, 0)
    extra = 9*depth + (0 if even else 15)
    for branch, (route, row) in enumerate(zip(routes, rows, strict=True)):
        field = ElectricField(edges, dict(zip(edges, map(int, f), strict=True)))
        labels = blank.copy()
        integrated = 0
        for leg, direction in enumerate((route, route[::-1])):
            for edge in direction:
                if edge is not None:
                    i, j = edge
                    term = swap_term(labels[i], labels[j], field.read(i, j))
                    field.apply_term(i, j, term)
                    labels[i], labels[j] = labels[j], labels[i]
                field.step()
                assert field.divergence() == {i: CHARGE_THIRDS[x] for i, x in labels.items()}
                power = [int(field.read(*e))**2 for e in edges]
                integrated += sum(power)
            if leg == 0:
                assert row["cuts"] == (sum(power[12:]), sum(power[:11]), power[11])
                assert row["cuts"] == ((base[0]+extra, base[1]+extra, 9) if branch else base)
                assert field.read(10, 11) == (3 if branch else 0)
                assert row["A"] == dict(load=(5, 6, 1)[branch], thirds=-3*bool(branch),
                                        twice_t3=-bool(branch), six_y=-3*bool(branch))
                assert row["B"]["load"]+row["A"]["load"] == 9
        assert labels == blank
        assert integrated == row["phase_sum"]
        np.testing.assert_array_equal([field.read(*e) for e in edges], f)


def test_coherent_recombination_with_pulse_and_route_compensation():
    rows = s.comparison(s.MATCH, 0)
    assert [r["phase_sum"] for r in rows] == [4176, 5423, 4067]
    h = np.array([29, 38, 38])/108
    route = np.array([4176, 5423, 4067])/108
    a = np.array([5, 6, 1])
    b = 9-a
    orthogonal = np.array([[1., 0, 0], [0, 2, -1], [0, 1, 2]])/np.sqrt([1, 5, 5])
    start = np.array([1., 1., 0])/np.sqrt(2)
    for x, y, t in product((0., s.ANGLE, .321), (0., s.ANGLE, .129), (0, 1, 71)):
        after = np.exp(-1j*(route+t*h+x*a+y*b))*(orthogonal @ start)
        finish = orthogonal.T @ (np.exp(1j*route)*after)
        hand = 2*np.conj(finish[0])*finish[1]
        assert s.fringe(rows, t, x, y) == pytest.approx(hand)
        assert abs(finish[2])**2 == pytest.approx((1-abs(hand)**2)/2)
    assert abs(s.fringe(rows, 0, np.pi/5)) == pytest.approx(.6)
    uncorrected = (4*np.exp(-1247j/108)+np.exp(109j/108))/5
    assert 1.0 < np.angle(uncorrected) < 1.03


def test_discrete_offset_and_sharpness():
    for k in range(-100, 101):
        n = 1+5*k
        assert n*n+3*n >= 4
        assert np.exp(-1j*s.ANGLE*n) == pytest.approx(np.exp(-1j*s.ANGLE))
    assert 4*1+(-4) == 0 and (4*1+16)/5 == 4
    # A mean hypercharge alone would also admit a vacuum and a double.
    assert (1+np.exp(-2j*s.ANGLE))/2 != pytest.approx(np.exp(-1j*s.ANGLE))


def test_all_count_intervals_and_failures(capsys):
    s.main()
    assert len(capsys.readouterr().out.splitlines()) == 10
    for invalid in (np.zeros((2, 2), int), np.full((4, 2), -1), np.full((4, 2), s.SHOTS//2),
                    np.tile([0, s.SHOTS//2], (4, 1))):
        with pytest.raises(ValueError):
            s.infer(invalid)
    with pytest.raises(ValueError):
        s.prepare(s.MATCH, 5)
