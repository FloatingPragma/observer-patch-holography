"""Falsification tests for the two forecasts without the law or a spectral fit."""

import numpy as np
import pytest
from scipy.linalg import expm

from ...words import carrier
from .field import boundary
from .launch import fourier
from .predict import ERROR, LOCAL_ERROR, TICKS, book, book_each, census, individual, lower, repetitions
from .world import COUNTS


def signed(z, rng, width):
    a = np.stack((z.real, z.imag), axis=-1)
    return np.clip(a+rng.uniform(-width, width, size=a.shape), -1., 1.)


def test_asymmetric_loss_and_hidden_returns():
    rng = np.random.default_rng(116)
    f = fourier()
    far = np.isin(np.subtract.outer(np.arange(5), np.arange(5)) % 5, [2, 3])
    grid, full, later = {}, {}, {}
    for step in TICKS:
        # A forward step plus nonuniform loss, frame changes and leakage.
        h = rng.normal(size=(11, 11))+1j*rng.normal(size=(11, 11))
        mix = expm(.006*(h-h.conj().T))
        c = np.eye(11, dtype=complex)
        c[:5, :5] = np.roll(np.eye(5), 1, axis=0)
        c = (mix @ c)*rng.uniform(.97, 1., size=11)
        later[step] = np.sum(abs((c @ c)[:5, :5]*far)**2, axis=0)
        d = c[:5, :5]
        g = np.diag(f.conj().T @ d @ f)
        grid[step] = signed(g, rng, ERROR)
        full[step] = signed(d, rng, LOCAL_ERROR)
        angular = grid[step] @ [1., 1j]
        panel = full[step] @ [1., 1j]
        assert lower(g, ERROR*2**.5, spread=ERROR*2**.5) <= lower(angular, ERROR*2**.5)
        bound = individual(d, spread=LOCAL_ERROR*5*2**.5)
        assert np.all(bound <= individual(panel))
        assert np.all(individual(panel) <= later[step])
    small = book(grid)
    wide = book_each(full)
    assert .6 < small["lower"] <= later[small["read_at"]//2].mean()
    assert min(wide["lower"]) > .6
    assert np.all(wide["lower"] <= later[wide["read_at"]//2])
    assert repetitions(.6)["early_means"] == 90
    assert repetitions(.6, each=True)["early_means"] == 450


def test_directed_step_and_impossible_or_missing_means():
    f = fourier()
    move = np.roll(np.eye(5), 1, axis=0)
    g = np.diag(f.conj().T @ move @ f)
    assert lower(g, 0., targets=(2,)) > .99999
    assert lower(g, 0., targets=(3,)) < 1e-14
    assert lower(g/2, 0.) == 0.
    assert not individual(move/2).any()
    assert not individual(np.eye(5)).any()
    with pytest.raises(ValueError):
        individual(np.ones((5, 5)))
    with pytest.raises(ValueError):
        book_each({})
    with pytest.raises(ValueError):
        book({k: np.full((5, 2), np.nan) for k in TICKS})
    with pytest.raises(ValueError):
        lower(g, 0., targets=(2, 2))


def test_keep_bad_outcomes_and_reject_wrong_copies():
    net = carrier(1)
    rim = boundary(net, 3, spread=True)
    links = rim.links(COUNTS)
    records = [(0, None)]
    for count, link in zip(COUNTS, links[:, 3], strict=True):
        records.append((0, (count, rim.outward, link, (-link) % 13)))
    assert census(records, 3) == dict(failed=1, multiple=130, origin=16, adjacent=32, far=32)
    with pytest.raises(ValueError):
        census(records, 3, spread=False)
    with pytest.raises(ValueError):
        census([(0, (count, rim.outward, link, (1-link) % 13))], 3)
    with pytest.raises(ValueError):
        census([(0, (count, rim.outward, np.roll(link, 1), -np.roll(link, 1) % 13))], 3)
    with pytest.raises(ValueError):
        census([], 0)
