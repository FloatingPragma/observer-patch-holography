"""Tide likelihood checks independent of the decoder's recursive filter."""
import json
from types import SimpleNamespace

import numpy as np
import pytest

from . import law, read


def _sample():
    c = SimpleNamespace(area=np.array([.8, 1.2, 1.1]),
                        edges=np.array([[0, 1], [0, 2], [1, 2]]),
                        weight=np.array([.7, 1.1, 1.3]), radius=2.)
    C = np.eye(3)[c.edges[:, 0]] - np.eye(3)[c.edges[:, 1]]
    G = np.sqrt(c.weight[:, None]/c.area) * C
    m = np.sqrt(1.5)/(2*c.radius)
    rng = np.random.default_rng(218)
    tape = {key: rng.normal(size=(4, 3)) for key in ("lo", "hi", "close")}
    tape["rate"] = rng.normal(size=(4, 3, 4))
    tape["rate"][:, :, 3] = 0
    d = rng.uniform(.12, .89, (4, 3))
    drive = rng.integers(-1, 2, (4, 3)) @ G
    return c, G, m, tape, d, drive


def _raw(c, G, m, tape, d, drive, pin, keep):
    """Factor one dense covariance on *raw* edge means, pins and rates.

    Correct the resulting density for the omitted pure errors and Jacobian
    when changing from raw position columns to the position estimate.
    """
    h = s = 1/3
    n, q = d.shape
    B = np.vstack((G, m*np.eye(q)))
    b = len(B)
    block = 4*b + 2*q
    noise = np.eye(2*q+n*block+1)
    x = np.sqrt(1.5)*noise[:q]
    p = np.sqrt(1.5)*noise[q:2*q]
    affine, observed, ends = [], [], []
    raw_adjustment = np.zeros(n)

    def position(t, y, error):
        affine.append(B @ x + error/np.sqrt(s))
        observed.append(y)
        perp = y - B @ np.linalg.lstsq(B, y, rcond=None)[0]
        raw_adjustment[t] += .5*((b-q)*np.log(2*np.pi/s) + s*(perp@perp)
                                  + np.linalg.slogdet(B.T @ B)[1])

    for t, share in enumerate(d):
        start = 2*q+t*block
        opening, left, middle, drift, closing, right = np.split(
            noise[start:start+block], np.cumsum([b, b, q, q, b]))
        edge_weights = (share[c.edges[:, 0]]+share[c.edges[:, 1]])/2
        pins = {"fixed": np.ones(q), "weighted": share, "matched": share/np.average(share,weights=c.area), "free": np.zeros(q)}[pin]
        spring = B.T @ np.diag(np.r_[edge_weights, pins]) @ B
        if keep != "rate":
            position(t, np.r_[.5*(tape["lo"][t]+tape["hi"][t]), tape["rate"][t, :, 0]],
                     opening)
        p += -h/2 * spring @ x + np.sqrt(s/4)*B.T @ left
        p[:, -1] += drive[t]
        if keep != "position":
            affine.append(p+middle/np.sqrt(2*s))
            observed.append(tape["rate"][t, :, 1])
        x += h*share[:, None]*p + np.sqrt(s/2)*drift
        if keep != "rate":
            position(t, np.r_[tape["close"][t], tape["rate"][t, :, 2]], closing)
        p += -h/2 * spring @ x + np.sqrt(s/4)*B.T @ right
        ends.append(sum(map(len, observed)))

    columns = np.vstack(affine)
    centre = columns[:, -1]
    stochastic = columns[:, :-1]
    lower = np.linalg.cholesky(stochastic @ stochastic.T)
    z = np.linalg.solve(lower, np.concatenate(observed)-centre)
    logs = -.5*(np.log(2*np.pi)+z*z)-np.log(lower.diagonal())
    return raw_adjustment + [v.sum() for v in np.split(logs, ends[:-1])]


@pytest.mark.parametrize("pin", ["fixed", "weighted", "matched", "free"])
@pytest.mark.parametrize("keep", ["position", "rate", "joint"])
def test_dense_raw_density(pin, keep):
    c, G, m, tape, d, drive = _sample()
    estimate = read.observations(c, G, m*m, tape)
    rates = tape["rate"][:, :, 1]
    actual = read.field(c, G, m*m, estimate, rates, drive, d, pin=pin, keep=keep)
    expected = _raw(c, G, m, tape, d, drive, pin, keep)
    np.testing.assert_allclose(actual, expected, atol=2e-11, rtol=0)


def test_marginalization_and_contrast():
    c, G, m, tape, d, drive = _sample()
    pos = read.observations(c, G, m*m, tape)
    rates = tape["rate"][:, :, 1]

    def score(p, r, k):
        return read.field(c, G, m*m, p, r, drive, d, keep=k)

    baseline = score(pos, rates, "position")
    tape["lo"] += 10
    tape["hi"] -= 10
    changed = read.observations(c, G, m*m, tape)
    # Condition on a given drive. The contrasts themselves do not enter the mean.
    np.testing.assert_allclose(score(changed, rates*0+np.nan, "position"), baseline)
    no_positions = (*pos[:2], np.full_like(rates, np.nan), np.full_like(rates, np.nan))
    np.testing.assert_array_equal(score(no_positions, rates, "rate"), score(pos, rates, "rate"))
    assert np.max(abs(score(pos, rates, "joint")-baseline-score(pos, rates, "rate"))) > 1e-4


def _hand_signs(signs, factors):
    # Reproduce independent complex hand pulses and actual resets.
    amplitude = np.ones(signs.shape[1], complex)
    odd = np.arange(len(amplitude)) % 2 != 0
    increments = []
    for obs, weight in zip(signs, factors):
        amplitude *= np.exp(-1j * np.pi/6 * weight)
        expect = np.where(odd, amplitude.imag, amplitude.real)
        measured = obs != 0
        probability = (1+obs[measured]*expect[measured])/2
        increments.append(np.log(probability).sum())
        amplitude[measured] = 1
    return np.array(increments)


def test_receiver_clock_and_exposure():
    folder = law.HERE / "records" / "L1-3502"
    log, _, signs, receipts = read.common.receive(folder)
    row, inputs, controls, hand, z = read.prepare(folder)
    c = inputs[0]
    assert row["receipts"] == receipts
    assert receipts[0]["active_sha256"] == receipts[1]["active_sha256"]
    meter = law.Tide()
    # The seed is removed from the delivered packet. No kick noise is used here.
    meter.open(dict(log, seed=0), c.edges)
    actual = []
    for j, share in enumerate(controls["tide"]):
        np.testing.assert_allclose(share, meter.share(), rtol=0, atol=2e-15)
        actual.append(meter.measure(j+1)[0]/(np.pi/6))
        meter.commit_rate(np.full_like(share, np.nan))
    expected = _hand_signs(signs, actual)
    np.testing.assert_allclose(hand["tide"], expected, rtol=0, atol=1e-10)
    np.testing.assert_allclose(row["hand_grid"][10], expected.sum(), atol=1e-10)
    faces = np.asarray(log["faces"])
    d = controls["tide"]
    linear = np.sqrt(2)*d[:, faces].mean(axis=2)
    np.testing.assert_allclose(hand["linear"], _hand_signs(signs, linear), atol=1e-10)
    np.testing.assert_allclose(z[0], -np.log(d[0]/(1-d[0])), atol=2e-15)
    assert np.any(np.abs(linear-np.asarray(actual)) > .01)
    assert np.any((signs != 0).sum(axis=0) > 1)


def test_held_calibration_and_split():
    scores = json.loads((law.HERE / "scores.json").read_text())
    small = [t for t in scores["trials"] if t["level"] == 1]
    large = [t for t in scores["trials"] if t["level"] == 2]
    assert len(small) == len(large) == 4
    grid = np.sum([t["hand_grid"] for t in small], axis=0)
    np.testing.assert_allclose(scores["training"], grid)
    assert scores["hand_calibration"] == np.argmax(grid)/10
    assert all("from_hand" not in t["gains"]["position"] for t in small)
    for mode in ("position", "joint", "rate"):
        expected = sum(sum(t["gains"][mode]["from_hand"][t["writes"]//2:]) for t in large)
        np.testing.assert_allclose(scores["summary"]["2"]["late"][mode]["from_hand"], expected)
