"""Check the applied statements and independent finite implementations."""

from dataclasses import replace

import numpy as np
import pytest

from ...interchange.fork import AXES, I
from .. import survey
from . import clock, electric, experiment, repeat, spin


@pytest.fixture(scope="module")
def pattern():
    return repeat.recover(survey.recover(), True)[0]


@pytest.mark.parametrize("length", (4, 6, 8))
@pytest.mark.parametrize("singles", (1, 2, 3))
def test_flow_and_dipoles(pattern, length, singles):
    paths = np.where(pattern.paths == 3, singles, 1)
    result = electric.direct(replace(pattern, paths=paths), length)
    price, *pairs = electric.survey(length, pattern.cost, singles)
    np.testing.assert_allclose([result[k] for k in ("single", "near", "both", "axial")],
                               [price, *pairs], rtol=0, atol=1e-13)
    assert result["pair_mean"] == pytest.approx(2*price, abs=1e-13)
    assert result["coincident"] == 0
    assert result["far"] > result["near"]
    assert clock.route_count(pattern.cost, length, pairs) == pytest.approx(singles)
    np.testing.assert_allclose(result["flags"], np.sin([2*np.sqrt(price), 4*np.sqrt(price)])**2,
                               rtol=0, atol=1e-13)


def test_geometry_and_ambiguity(pattern):
    data = survey.recover()
    # Isotropy alone leaves a family when the two kinds of double move can differ.
    assert repeat.axes(data, False, 1, flat=2)["isotropic"] == 933
    assert repeat.axes(data, True, 6, flat=2, inclined=2)["isotropic"] == 933
    base = electric.direct(pattern, 4)
    other = electric.direct(replace(pattern, paths=2*pattern.paths), 4)
    assert base["single"] == pytest.approx(2*other["single"])
    pairs = [other[k] for k in ("near", "both", "axial")]
    assert (6, 2, 2) in clock.candidates(pattern.cost, 4, [(p, p) for p in pairs])
    assert len(clock.candidates(pattern.cost, 4, [(.008, .021)]*3)) > 1
    paths = np.where(pattern.paths == 3, 1, np.where(pattern.directions[:, 0] == 0, 2, 3))
    changed = electric.direct(replace(pattern, paths=paths), 4)
    np.testing.assert_allclose(electric.survey(4, pattern.cost, 1, 2, 3),
                               [changed[k] for k in ("single", "near", "both", "axial")],
                               atol=1e-13, rtol=0)
    with pytest.raises(ValueError):
        clock.infer(.1, .2)
    with pytest.raises(ValueError):
        electric.survey(3, pattern.cost)
    with pytest.raises(ValueError):
        clock.route_count(pattern.cost, 8, [.01, .1, .1])


def test_small_matrix_turn(pattern):
    # Compare the spectrum of the complete transfer with the paid branch.
    n = 8
    axis = np.array([0., .6, .8])
    beta = .37
    field = electric.survey(n, pattern.cost)[0]
    for separated in (True, False):
        h = spin.kinetic(pattern, n, axis, beta, separated)
        j2 = spin.kinetic(pattern, n, axis, beta, separated, ports=True)
        np.testing.assert_allclose(h, j2, rtol=0, atol=1e-13)
        reverse = spin.kinetic(pattern, n, axis, -beta, separated)
        r = np.kron(1j*AXES[1], np.eye(n))
        np.testing.assert_allclose(r @ h.conj(), reverse @ r, rtol=0, atol=1e-13)
        np.testing.assert_allclose(r @ r.conj(), -np.eye(2*n), rtol=0, atol=1e-13)
        # Both a sharp booking effect and a sharp charge-side selection are even.
        sharp = np.kron(I, np.diag(np.arange(n) == 1))
        np.testing.assert_array_equal(sharp @ r, r @ sharp)
        values, modes = np.linalg.eigh(h)
        s = np.sqrt(np.maximum(values, 0.)/pattern.limit)
        j = (modes*s) @ modes.conj().T
        c = (modes*np.sqrt(1-s*s)) @ modes.conj().T
        turn = np.block([[c, -j], [j, c]])
        turn *= np.repeat(np.exp(1j*np.array([-field, field])), 2*n)[:, None]
        np.testing.assert_allclose(turn.conj().T @ turn, np.eye(4*n), rtol=0, atol=1e-13)
        prices = clock.angle(values, pattern.limit, field)
        actual = np.sort(np.angle(np.linalg.eigvals(turn)))
        np.testing.assert_allclose(actual, np.r_[-prices[::-1], prices], rtol=0, atol=1e-12)


def test_signed_pulse_and_order(pattern):
    field = electric.survey(128, pattern.cost)[0]
    full, x, _ = spin.assay(pattern, field)
    half, _, _ = spin.assay(pattern, field, beta=spin.BETA/2)
    assert half["max_error"] < .26*full["max_error"]
    _, y, _ = spin.assay(pattern, field, beta=-spin.BETA)
    np.testing.assert_allclose(x, -y, rtol=0, atol=1e-14)
    zero = spin.pulse(pattern, field, 32, repeat.Y, 0., False)
    np.testing.assert_array_equal(zero, 0.)


def test_two_homes():
    result = experiment.run()
    assert set(result["homes"]) == {1597151118, 1597151106}
    assert result["risk"] < .02
    low, high = result["limit"]["interval"]
    assert .00926350 < low < high < .00926353
    for home in result["homes"].values():
        assert home["census"] == dict(complete=933, second=0, present=56458, possible=85681)
        assert [x["isotropic"] for x in home["axes"]] == [933, 0]
        for trial in home["trials"]:
            lower, upper = trial["local"]["capacity"]
            assert lower < trial["paths"] < upper < lower+.02
            assert trial["local"]["triples"] == [(trial["paths"], 1, 1)]
            work = trial["field"]
            assert (.00925 < work < low if trial["paths"] == 3 else .01318 < work < .01320)
            read = trial["observation"]
            assert all(read["checks"])
            assert read["inferred"][0] < work < read["inferred"][1]
            assert read["meter"][0] < work < read["meter"][1]
            forecast, = trial["dipole_prices"]
            assert read["inferred"][0] < forecast < read["inferred"][1]
            for kind in ("ordinary", "opposite", "common"):
                assert read["purchase"]["low_"+kind] == [0., None]
                expected = [0., None] if kind == "common" else [1., 1.]
                assert read["purchase"]["high_"+kind] == expected
            control = trial["control"]
            np.testing.assert_allclose(control["sampled"], [control[k] for k in
                                       ("reciprocal", "additive", "half_gain")],
                                       rtol=0, atol=1e-8)
            assert .99 < control["reciprocal"] < 1
            assert control["half_gain"] < .26 and control["additive"] < .2
            assert control["common_after"] > 1.7
            for turn in trial["angular"]:
                assert turn["max_error"] < .00008
                assert abs(turn["selected"]/turn["forecast"]-1) < .0002
                assert turn["separated"] < 1e-24
                assert turn["same"] < 1e-24 < 1e-12 < turn["opposite"]
            assert trial["exchange"]["terminals"] == [[3, -3], [0, 0]]
            for row in trial["exchange"]["comparisons"]:
                np.testing.assert_allclose(row, [1., 0., -1., .5], rtol=0, atol=1e-8)
