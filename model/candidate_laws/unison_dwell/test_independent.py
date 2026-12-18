"""Independent checks of rate densities and reached hand outcomes.

The small settlements are unit tests. For a given rate trajectory its predictable
coefficients can be frozen to evaluate the joint density at that trajectory.
No distribution conditional on the entire feedback bit string is assumed.
"""
import numpy as np
import pytest

from ..unison import candidate, observer, reader
from ..unison.round_screen import geometry
from . import law, read, reserve
from .action import Action
from .curvature import Conformal


def _delivered(meter, level=0, seed=1801):
    log, data, book = candidate.simulate(
        level, seed, meter=meter, lab=meter, drift_share=getattr(meter, "share", None)
    )
    info, tape, hands, first = observer.delivered(log, data, book, 0, corner_bundle=True)
    last = observer.delivered(
        log, data, book, len(info["faces"]) - 1, corner_bundle=True
    )[3]
    assert first["active_sha256"] == last["active_sha256"]
    rate = tape["rate"][:, :, 1]
    flow = reader.verify(info, dict(lo=tape["lo"], hi=tape["hi"], rate=rate,
                                    close=tape["close"]))[0]
    # Threshold and one-write delay computed independently of law.busy.
    bit = np.zeros_like(rate, dtype=int)
    bit[1:] = np.abs(rate[:-1]) >= np.sqrt(6.0)
    assert np.any(bit) and np.any(np.diff(bit, axis=0) < 0)
    np.testing.assert_array_equal(tape["lab"], bit[:, info["faces"]])
    return info, tape, hands, rate, flow, 1 - bit / 2


def _dense(chart, flow, share, action=False, curvature=False):
    """Affine columns for the common input, every recoil and every rate error.

    Opening and closing position imprecision integrates out. Their conjugate
    recoils stay, with the original detector gain even on slow sites.
    """
    n, q = share.shape
    edge_count = len(chart.edges)
    h = s = 1 / 3
    incidence = np.eye(q)[chart.edges[:, 0]] - np.eye(q)[chart.edges[:, 1]]
    gradient = np.sqrt(chart.weight[:, None] / chart.area) * incidence
    pin = np.sqrt(1.5) / (2 * chart.radius)
    meter = np.vstack((gradient, pin * np.eye(q)))
    noises = 2 * len(meter) + 2 * q
    basis = np.eye(2 * q + n * noises + 1)
    x = np.sqrt(1.5) * basis[:q]
    p = np.sqrt(1.5) * basis[q:2*q]
    rows = []
    for t, d in enumerate(share):
        start = 2 * q + t * noises
        left, error, drift, right = np.split(
            basis[start:start + noises], len(meter) + np.array([0, q, 2*q]))
        exposure = d if action else np.ones(q)
        e = d[chart.edges]
        link = (e[:, 0] + e[:, 1]) / 2 if action else e[:, 0] * e[:, 1]
        assert len(link) == edge_count
        # Construct directly from positive local energies.
        shear = meter.T @ np.diag(np.r_[link, exposure]) @ meter
        if curvature:
            # The extra curvature term can have either sign. This computes
            # the area-normalized Laplacian directly from incident edges.
            lap = incidence.T @ (chart.weight * (incidence @ d)) / chart.area
            shear += np.diag(lap / 4)
        p += -h/2 * (shear @ x) + np.sqrt(s/4) * (meter.T @ left)
        p[:, -1] += gradient.T @ flow[t]
        rows.append(p + error / np.sqrt(2*s))
        x += h * exposure[:, None] * p + np.sqrt(s/2) * drift
        p += -h/2 * (shear @ x) + np.sqrt(s/4) * (meter.T @ right)
    return np.stack(rows)


def _increments(matrix, outcomes):
    """Factor the dense joint rate covariance once, then group by write."""
    size = outcomes.size
    affine = matrix.reshape(size, -1)
    noise, centre = affine[:, :-1], affine[:, -1]
    lower = np.linalg.cholesky(noise @ noise.T)
    z = np.linalg.solve(lower, outcomes.ravel() - centre)
    logp = -0.5 * (np.log(2 * np.pi) + z**2) - np.log(np.diag(lower))
    return np.column_stack((logp.reshape(outcomes.shape).sum(axis=1),
                            (z**2).reshape(outcomes.shape).mean(axis=1)))


@pytest.mark.parametrize("action", [False, True])
def test_feedback_likelihood_on_actual_path(action):
    info, tape, signs, rate, flow, share = _delivered(Action() if action else law.Dwell())
    surface = geometry.chart(info["faces"])
    gradient, m2 = read.matrices(surface)
    unweighted = np.ones_like(share)
    scores = read.score(info, tape, signs)["scores"]
    for name, factors in (("dwell", share), ("fixed", unweighted),
                          ("opposite", share[:, surface.opposite])):
        dense = _increments(_dense(surface, flow, factors, action), rate)
        actual = read.likelihood(rate, flow @ gradient, gradient, m2, factors,
                                 surface.edges, action=action)
        np.testing.assert_allclose(actual, dense, atol=2e-11, rtol=2e-12)
        key = {"dwell": "action", "fixed": "fixed", "opposite": "antipodal_action"}[name] if action else name
        np.testing.assert_allclose(scores[key]["rate"], dense[:, 0], atol=2e-11, rtol=2e-12)
        np.testing.assert_allclose(scores[key]["chi"], dense[:, 1], atol=2e-11, rtol=2e-12)
    # All models open with full exposure. Their later covariances differ.
    np.testing.assert_allclose(scores["dwell"]["rate"][0], scores["fixed"]["rate"][0])
    assert not np.allclose(scores["dwell"]["rate"][1:], scores["fixed"]["rate"][1:])


def test_common_mode_is_blind_only_for_edge_exposure():
    info, _, _, _, flow, share = _delivered(law.Dwell())
    surface = geometry.chart(info["faces"])
    v = np.sqrt(surface.area / surface.area.sum())
    def projected(factors, active):
        return np.einsum("j,tjk->tk", v, _dense(surface, flow, factors, active))
    fixed = projected(np.ones_like(share), False)
    # Same affine columns implies equality for every noise realization.
    np.testing.assert_allclose(projected(share, False), fixed, atol=1e-13)
    assert np.max(np.abs(projected(share, True) - fixed)) > 1e-3


def test_private_hand_score_by_projectors():
    info, tape, signs, _, _, share = _delivered(law.Dwell(), level=1, seed=2802)
    factors = share[:, info["faces"]].mean(axis=2)
    X = np.array([[0, 1], [1, 0]])
    Y = np.array([[0, -1j], [1j, 0]])
    state = np.ones((signs.shape[1], 2), dtype=complex) / np.sqrt(2)
    expected = []
    for angles, observed in zip(factors, signs, strict=True):
        state[:, 1] *= np.exp(-1j * np.pi * angles / 6)
        loss = 0.0
        for i in np.flatnonzero(observed):
            plus = (np.eye(2) + (Y if i % 2 else X)) / 2
            p_plus = np.vdot(state[i], plus @ state[i]).real
            loss += (p_plus - int(observed[i] > 0))**2
            state[i] = 1 / np.sqrt(2)
        expected.append((np.count_nonzero(observed), loss))
    np.testing.assert_allclose(read.clock(signs, factors), expected, atol=1e-12)
    scored = read.score(info, tape, signs)
    np.testing.assert_allclose(scored["scores"]["dwell"]["loss"], np.array(expected)[:, 1])
    # Check that a reversed Y sign would be detectable.
    flipped = signs.copy()
    flipped[:, 1::2] *= -1
    assert not np.allclose(read.clock(flipped, factors), expected)


def test_current_write_bits_and_changed_public_copy_are_rejected():
    info, tape, signs, rate, _, _ = _delivered(law.Dwell())
    simultaneous = law.busy(rate)[:, info["faces"]]
    altered = tape["lab"].copy()
    altered[1, 0, 0] ^= 1
    for wrong in (simultaneous, altered):
        with pytest.raises(ValueError, match="decision memory"):
            read.score(info, dict(tape, lab=wrong), signs)


@pytest.mark.parametrize("meter", [law.Dwell(), law.Dwell(False), Action(),
                                   Conformal(), reserve.Reserve()])
def test_half_kick_on_basis_of_corner_inputs(meter):
    """Bench check of the linear coefficient only, with noise set to zero."""
    from ..chime import sphere

    class ZeroNoise:
        def normal(self, size):
            return np.zeros(size)

    faces = sphere.sphere(0).tolist()
    chart = geometry.chart(faces)
    q = len(chart.area)
    meter.open(dict(faces=faces, seed=1), chart.edges)
    meter.rng = ZeroNoise()
    meter.commit_rate(np.tile([3., 0., -3.], q // 3))
    d = np.tile([0.5, 1., 0.5], q // 3) if meter.enabled else np.ones(q)
    gradient, m2 = read.matrices(chart)
    if isinstance(meter, reserve.Reserve):
        degree = np.bincount(chart.edges.ravel(), weights=np.repeat(chart.weight, 2))
        d = (degree + m2 * chart.area * d) / (degree + m2 * chart.area)
        np.testing.assert_allclose(meter.share(), d, atol=1e-14)
    if isinstance(meter, Action):
        coeff, pin = d[chart.edges].mean(axis=1), d
    else:
        coeff, pin = d[chart.edges].prod(axis=1), np.ones(q)
    K = gradient.T @ np.diag(coeff) @ gradient + m2 * np.diag(pin)
    if isinstance(meter, Conformal):
        root = np.sqrt(chart.area)
        K += np.diag((gradient.T @ gradient @ (root * d)) / (4 * root))
    for first in (True, False):
        for x in np.eye(q):
            # The unweighted coherent edge stroke precedes the meter.
            p = -(gradient.T @ gradient @ x) / 6
            reported, impulse = meter.kick(x, p, 2, first)
            np.testing.assert_allclose(p, -(K @ x) / 6, atol=1e-13)
            np.testing.assert_allclose(reported, np.sqrt(m2) * x, atol=1e-13)
            assert not impulse.any()


@pytest.mark.parametrize("model", [Conformal, reserve.Reserve])
def test_curved_likelihood_with_nonuniform_areas(model):
    info, _, _, rate, flow, shares = _delivered(model(), level=1, seed=2802)
    surface = geometry.chart(info["faces"])
    assert np.ptp(surface.area) > 0.1
    gradient, m2 = read.matrices(surface)
    if model is reserve.Reserve:
        bits = np.rint(2*(1-shares)).astype(int)
        shares = reserve.replay(surface, rate)
        for t in range(1, len(shares)):
            expected = reserve.advance(surface, shares[t-1], bits[t])
            np.testing.assert_allclose(shares[t], expected, atol=1e-14, rtol=1e-14)
    dense = _increments(_dense(surface, flow, shares, action=True, curvature=True), rate)
    actual = read.likelihood(rate, flow @ gradient, gradient, m2, shares,
                             surface.edges, action=True, curvature=True)
    np.testing.assert_allclose(actual, dense, atol=2e-11, rtol=2e-12)
    omitted = read.likelihood(rate, flow @ gradient, gradient, m2, shares,
                              surface.edges, action=True, curvature=False)
    np.testing.assert_allclose(actual[0], omitted[0], atol=1e-12, rtol=1e-12)
    assert np.max(np.abs(actual[1:, 0] - omitted[1:, 0])) > 1e-7


@pytest.mark.parametrize("level", [1, 2])
def test_monotone_share_bound_and_frozen_energy(level):
    from ..chime import sphere

    chart = geometry.chart(sphere.sphere(level))
    gradient, m2 = read.matrices(chart)
    a, b = chart.edges.T
    w = chart.weight
    degree = np.bincount(chart.edges.ravel(), weights=np.repeat(w, 2)) / chart.area
    h = 1 / 3
    assert h**2 * (17 * degree.max() / 8 + m2) < 4
    rng = np.random.default_rng(2719)
    d = np.ones(len(chart.area))
    for t in range(128):
        bits = rng.integers(0, 2, size=len(d))
        new = reserve.advance(chart, d, bits)
        assert np.all(new <= d) and np.min(new) >= 0.5
        d = new
        lap = np.zeros_like(d)
        np.add.at(lap, a, w * (d[a] - d[b]))
        np.add.at(lap, b, w * (d[b] - d[a]))
        lap /= chart.area
        assert np.all(lap >= m2*(0.5 - d) - 1e-13)
        potential = m2*d + lap/4
        assert np.all(potential >= m2/2 - 1e-13)
    K = gradient.T @ (((d[a]+d[b])/2)[:, None]*gradient) + np.diag(potential)
    M = K - h**2/4 * (K * d) @ K
    assert np.linalg.eigvalsh(M)[0] > 0
    x, p = rng.normal(size=(2, len(d)))
    before = x @ M @ x + d @ p**2
    p -= h/2 * (K @ x)
    x += h*d*p
    p -= h/2 * (K @ x)
    np.testing.assert_allclose(x @ M @ x + d @ p**2, before, rtol=1e-13)
