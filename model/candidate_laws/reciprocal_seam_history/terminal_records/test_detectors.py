import numpy as np
import pytest

from . import detectors as d
from . import delft
from ..replay.pair_enrollment import Pair


def test_search_on_the_complete_pauli_simplex():
    rng = np.random.default_rng(12871)
    for weights in rng.dirichlet(np.ones(4), 35):
        rho = d.strict_output(weights)
        _, inferred = d.cartesian(rho)
        np.testing.assert_allclose(weights, inferred, atol=1e-14)
    for weights in ((.5, .5), [2, -1, 0, 0], [1, np.nan, 0, 0], np.array([1+1j, 0, 0, 0])):
        with pytest.raises(ValueError):
            d.strict_output(weights)
    outcomes = d.search()
    assert outcomes["identity"]["trials"][-1]["score"] == pytest.approx(2*np.sqrt(2))
    assert outcomes["dephase_Z"]["trials"][-1]["score"] == pytest.approx(np.sqrt(2))
    assert outcomes["uniform"]["trials"][-1]["score"] == pytest.approx(0)


def test_trusted_stabilizers_identify_fidelity_without_bell_diagonality():
    rng = np.random.default_rng(4101)
    ray = rng.normal(size=4) + 1j*rng.normal(size=4)
    ray /= np.linalg.norm(ray)
    rho = np.outer(ray, ray.conj())
    errors, pop = d.cartesian(rho)
    assert pop[0] == pytest.approx(abs(np.vdot(d.SINGLET, ray))**2)
    _, s = d.tilted(rho, 1)
    assert s == pytest.approx(2*np.sqrt(2)*(1-errors[0]-errors[2]))
    # Complex conjugation flips Y; a product |+Y,+Y> must agree on Y.
    plus_y = np.array([1, 1j]) / np.sqrt(2)
    product = np.kron(plus_y, plus_y)
    errors, _ = d.cartesian(np.outer(product, product.conj()))
    np.testing.assert_allclose(errors, [.5, 1, .5], atol=2e-15)


def test_all_misses_are_scored_and_one_new_axis_suffices():
    rho = d.strict_output([1, 0, 0, 0])
    eta = 2/(1+np.sqrt(2))
    banks, score = d.tilted(rho, eta)
    assert score == pytest.approx(2)
    np.testing.assert_allclose(banks[:, :, 2, 2], (1-eta)**2)
    np.testing.assert_allclose(banks[:, :, :2, 2].sum(axis=-1), eta*(1-eta))
    assert d.tilted(rho, .75)[1] < 2 < d.tilted(rho, .875)[1]
    assert d.single_rotation()["best_score"] == pytest.approx(1+np.sqrt(2))


def test_source_orientation_survives_crossing_paths_on_an_asymmetric_preparation():
    rho = np.diag([0, 1, 0, 0])
    routes = ((2, 5, 1, 10), (4, 3, 7, 0))
    for order in ((0, 2), (2, 0)):
        bank, _ = d.booked_readouts(Pair(cut=9, loads=order, routes=routes), rho)
        expected, _ = d.tilted(rho, 1.)
        np.testing.assert_allclose(bank, expected)
        with pytest.raises(ValueError, match="ascending"):
            d.booked_readouts(Pair(cut=9, loads=order, routes=routes[::-1]), rho)
        with pytest.raises(ValueError, match="strict write"):
            d.booked_readouts(Pair(cut=14, loads=order, routes=routes), rho)
        with pytest.raises(ValueError, match="strict write"):
            d.booked_readouts(Pair(cut=9, loads=order, routes=((2, 2, 1, 10), routes[1])), rho)


def test_delft_herald_bounds_and_original_outcome_table():
    kwargs = dict(c1=0, t1=5426350, c2=1, t2=5425700+250000, excited=(0, 0), invalid=(251, 0))
    assert delft.event_ready(**kwargs)
    assert not delft.event_ready(**(kwargs | {"t1": np.uint64(0)}))
    for change in ({"invalid": (250, 0)}, {"excited": (1, 0)}, {"t1": 5426349},
                   {"t2": kwargs["t2"] + 52450}, {"c2": 0}):
        assert not delft.event_ready(**(kwargs | change))
    for change in ({"invalid": ()}, {"excited": (0,)}, {"excited": (0, 0, 0)},
                   {"invalid": (False, 251)}, {"c2": True}, {"t1": float("nan")}):
        with pytest.raises(ValueError):
            delft.event_ready(**(kwargs | change))
    bins = np.array([[[[23, 4], [3, 23]], [[30, 5], [11, 33]]],
                     [[[24, 6], [10, 22]], [[6, 21], [20, 4]]]])
    result = delft.statistics(bins)
    assert (result["enrolled"], result["wins"]) == (245, 196)
    assert result["score"] == pytest.approx(2.42249987)
    assert result["published_local_null_upper_tail"] == pytest.approx(.03917464)
    assert result["ideal_independent_singlet_lower_tail"] == pytest.approx(.013752988)
    with pytest.raises(ValueError):
        delft.statistics(bins * 0)
    for dtype in (np.int64, np.uint64):
        with pytest.raises(ValueError, match="integer range"):
            delft.statistics(np.full((2, 2, 2, 2), 2**60+1, dtype=dtype))


def test_delft_photon_heralds_and_station_validity_are_distinct():
    def row(a, b, read_a, read_b, *, t1=5426350, c2=1, excite=0, marker=0):
        return ("time", 1, 1, t1, 0, (5426350, 5425700)[c2]+250000, c2, a, b,
                0, 0, read_a, read_b, excite, 0, marker, 0)

    trials = [row(0, 0, 0, 10620), row(0, 1, 10621, 14320),
              row(1, 0, 14321, 10621), row(1, 1, 14320, 0),
              row(0, 0, 14320, 14320, c2=0), row(0, 0, 14320, 14320, t1=5426349),
              row(0, 0, 0, 0, excite=1), row(0, 0, 0, 0, marker=250)]
    result = delft.count_events(trials)
    assert result["recorded_two_photon_attempts"] == 8
    assert result["both_photons_in_windows"] == 7
    assert result["central_opposite_channel_heralds"] == 6
    assert result["central_with_no_excitation"] == result["central_with_valid_markers"] == 5
    assert result["enrolled_by_setting"] == [[1, 1], [1, 1]]
    assert result["setting_outcome_counts_minus_plus"] == [
        [[[1, 0], [0, 0]], [[0, 0], [0, 1]]],
        [[[0, 1], [0, 0]], [[0, 0], [1, 0]]]]


def test_cartesian_postprocessing_has_a_sharp_single_input_error():
    result = d.local_analyzer()
    assert result["minimum_worst_input_click_error"] == pytest.approx((1-1/np.sqrt(2))/2)
    assert result["spin_rotation_then_Z_score"] == pytest.approx(2*np.sqrt(2))
    # A biased threshold or random constant cannot improve the worst input.
    rng = np.random.default_rng(815)
    vertices = [np.zeros((2, 2)), d.I] + [(d.I+s*a)/2 for a in (d.X, d.Y, d.Z) for s in (-1, 1)]
    target = (d.I + (d.Z-d.X)/np.sqrt(2))/2
    for weights in rng.dirichlet(np.ones(8), 128):
        effect = sum(w*p for w, p in zip(weights, vertices, strict=True))
        assert np.linalg.norm(target-effect, ord=2) >= result["minimum_worst_input_click_error"]-1e-14
