"""Independent Gauss and amplitude checks for the two-arm source."""

from fractions import Fraction

import numpy as np
import pytest

from model.candidate_laws.reciprocal_seam.electric import (
    CHARGE_THIRDS, ElectricField, repair_terms, swap_term,
)
from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import medium_source as s

# Word, neutral and switched integrated electric squares for the two media.
PANELS = (
    ("01011001", (1266, 1284), (1116, 1278)),
    ("10011001", (1476, 1494), (1224, 1386)),
    ("010110011001", (2868, 2886), (2496, 2730)),
    ("100101100101", (2940, 2958), (2496, 2730)),
)


def test_all_shutters():
    w, _ = s.fork.source()
    for m, chords, exits in ((8, 5, 26), (12, 8, 37)):
        edges, inside, outside = s.aperture(m)
        assert (len(edges), len(inside), len(outside)) == (5*m, chords, exits)
        owners = set(sum(edges, ()))
        assert len(owners) == 5*m+1
        opened = {tuple(sorted(e)) for e in edges}
        for i in owners:
            for j in w["peers"][i, w["enrolled"][i]]:
                e = tuple(sorted((i, j)))
                if j in owners:
                    assert (e in opened)+(e in inside) == 1
                else:
                    assert e in outside


def replay(left, right, vacancies, swapped):
    """Solve the tree cuts by matrix inversion and use the registered flux stepper."""
    m = len(left)
    edges = s.aperture(m)[0]
    state = s.preparation(left, right, vacancies)
    owners = sorted(state)
    incidence = np.zeros((len(owners), len(edges)), int)
    for k, (i, j) in enumerate(edges):
        incidence[owners.index(i), k] = 1
        incidence[owners.index(j), k] = -1
    rho = np.array([CHARGE_THIRDS[state[i]] for i in owners])
    f = np.rint(np.linalg.solve(incidence[:-1], rho[:-1])).astype(int)
    np.testing.assert_array_equal(incidence@f, rho)
    field = ElectricField(edges, dict(zip(edges, map(int, f), strict=True)))
    has_lower = bool(left[0]) != swapped
    term, = [t for t in repair_terms(6, 0, field.read(10, 11))
             if t.collar == (1, 2) and (t.left == s.L) == has_lower]
    costs = []

    def step(i=None, j=None, column=None):
        if i is not None:
            if column is None:
                column = swap_term(state[i], state[j], field.read(i, j))
            field.apply_term(i, j, column)
            state[i], state[j] = column.left, column.right
        field.step()
        for owner, outward in field.divergence().items():
            assert outward == CHARGE_THIRDS[state[owner]]
        costs.append(sum(int(field.read(x, y))**2 for x, y in edges))

    step(10, 11, term)
    if vacancies:
        path = ((11,) if has_lower else ()) + s.A[:m] + (s.CUSTODY[m],)
        if not has_lower:
            step()
        for i, j in zip(path, path[1:]):
            step(i, j)
        for i, j in zip(path[-2::-1], path[-3::-1]):
            step(i, j)
        if not has_lower:
            step()
    else:
        for _ in range(2*m+1):
            step()
    return state, {edge: field.read(*edge) for edge in edges}, tuple(costs)


@pytest.mark.parametrize("word,empty,upper", PANELS)
@pytest.mark.parametrize("vacancies", (True, False))
def test_gauss_and_strict_phase(word, empty, upper, vacancies):
    left = tuple(map(int, word))
    right = tuple(1-x for x in left)
    m = len(left)
    assert word in s.WORDS[m]
    paths = s.launches(left, right, vacancies)
    amplitudes = s.load(left, right, vacancies)
    costs = empty if vacancies else upper
    for i, path in enumerate(paths):
        state, flux, steps = replay(left, right, vacancies, bool(i))
        assert len(steps) == 2*m+2
        assert (state, flux, steps) == (path.labels, path.flux, path.costs)
        assert sum(steps) == costs[i]
        sign = -1 if state[10] == s.L else 1
        assert amplitudes[i] == pytest.approx(sign*np.exp(-1j*costs[i]/108)/np.sqrt(2))
        assert state[s.CUSTODY[m]] == (s.U if vacancies else 0)
    x, y = paths
    assert {e for e in x.flux if x.flux[e] != y.flux[e]} == {(10, 11)}
    assert y.flux[10, 11] == 3*(2*left[0]-1)
    if vacancies:
        assert x.costs[1:-1] == y.costs[1:-1]
    # The switch exchanges one occupied lower and a vacancy or neutral upper.
    for arm, direction in ((s.A, 1-2*left[0]), (s.B, 2*left[0]-1)):
        lo, hi = [s.readings([state.labels[i] for i in arm[:m]]) for state in paths]
        assert hi["load"]-lo["load"] == direction*int(vacancies)
        assert hi["thirds"]-lo["thirds"] == -3*direction
        assert hi["twice_t3"]-lo["twice_t3"] == (-1 if vacancies else -2)*direction
        assert hi["six_y"]-lo["six_y"] == (-3 if vacancies else 0)*direction
    delta = Fraction(1 if vacancies else m+1, 6)
    assert amplitudes[1]/amplitudes[0] == pytest.approx(-np.exp(-1j*float(delta)))
    for n in (0, 19):
        # Direct 2x2 final amplitudes, keeping the last electric step.
        hold = np.diag(np.exp(-1j*np.array([0, 1])/12))
        psi = np.linalg.matrix_power(hold, n) @ amplitudes
        minus = hold @ (psi-psi[::-1])/2
        assert s.central_minus(paths, n) == pytest.approx(np.linalg.norm(minus)**2)
    if not vacancies:
        bare = s.launches(left, right, vacancies=False, matched=False)
        assert bare[1].amplitude()/bare[0].amplitude() == pytest.approx(-np.exp(-1j/12))


def test_unmatched_and_invalid_inputs():
    # The two center fillings need to be complementary. The other sites need not be.
    x = (1, 1, 1, 1, 0, 0, 0, 0)
    y = (0, 1, 1, 1, 1, 0, 0, 0)
    assert s.central_minus(s.launches(x, y), 0) == pytest.approx(np.cos(1/12)**2)
    for bad in (x, y[:-1], (0,)*8, (0, 2, 1, 1, 0, 0, 0, 0)):
        with pytest.raises(ValueError):
            s.load(x, bad)
