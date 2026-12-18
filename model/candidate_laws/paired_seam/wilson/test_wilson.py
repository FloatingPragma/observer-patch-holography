"""Freeze the observer interface. Change geometry, preparation and controls."""

from math import pi

import numpy as np
import pytest
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import expm_multiply

from ...reciprocal_seam_v6.geometry import build_wilson_dirac, load_sphere
from .__main__ import supplied
from .exchange import compare
from .reader import infer, moment
from .source import Counts, band_check, generator, launch, tally


def test_density_and_only_two_exchange_channels_differ_at_half_filling():
    row = compare()
    assert row["half_filled_load"] == [0] * 6
    assert row["half_filled_two_channels"] == [-4, -2, -2, 0, 0, 0]
    assert row["return_load"] > 1 - 1e-12
    assert row["return_two_channels"] < 1e-12


@pytest.mark.parametrize("level,step", [(1, 0.08), (2, 0.036), (3, 0.014)])
def test_receipt_is_an_intervention_and_the_null_is_resolved(level, step):
    g = load_sphere(level)
    assert band_check(g, 4, step)
    mass = supplied(level)
    result = infer(tally(launch(g, mass, step=step)), 1e-8)
    assert result.exposure.low <= step <= result.exposure.high
    assert result.coupling.low < mass < result.coupling.high
    assert result.coupling.high - result.coupling.low < 0.001
    assert result.parity_spread.low > 0
    null = infer(tally(launch(g, step=step)), 1e-8)
    assert null.coupling.low == 0 and null.coupling.high < 0.012


def test_full_generator_compared_with_independent_spectral_formula():
    g = load_sphere(1)
    times = 0.07 * np.arange(1, 13)
    for connection in (False, True):
        h = build_wilson_dirac(g, use_spin_connection=connection)
        values, vectors = np.linalg.eigh(h.toarray())
        for home, spin, block in ((0, 0, "colour"), (17, 1, "weak")):
            data = launch(g, 2, origin=home, spin=spin, step=0.07,
                          connection=connection, block=block)
            flipped = data[:, :, 1].sum(axis=1).reshape(len(times), -1)
            freq = np.hypot(values, 2)
            kernel = 2 * np.sin(np.outer(times, freq)) / freq
            amplitudes = (kernel * vectors[2 * home + spin].conj()) @ vectors.T
            assert np.max(abs(abs(amplitudes)**2 - flipped)) < 1e-11
            counts = tally(data)
            result = infer(counts, 1e-7)
            assert result.coupling.low < 2 < result.coupling.high
            with pytest.raises(ValueError, match="inconsistent"):
                infer(Counts(counts.parity, counts.clock), 1e-7)


def test_sign_and_frequency_aliases_are_real():
    g = load_sphere(1)
    assert np.max(abs(launch(g, 2) - launch(g, -2))) < 1e-12
    assert not band_check(g, 4, 0.2)
    # A single spatial line can hide an entire extra half turn.
    def single(control):
        h = generator(csr_matrix((1, 1)), control, "colour")
        pulses = expm_multiply(-0.1j * h, np.eye(4)[0], start=0, stop=12, num=13)
        return abs(pulses)**2

    assert np.max(abs(single(2) - single(2 + pi / 0.1))) < 1e-11
    with pytest.raises(ValueError):
        infer(tally(launch(g, 1, conversion=0)))


def test_moment_identity_and_noisy_counts():
    rng = np.random.default_rng(202)
    phases = rng.uniform(0, 1.4, 30)
    weights = rng.dirichlet(np.ones(30))
    series = np.sin(np.outer(np.arange(1, 13), phases))**2 @ weights
    for n in range(1, 13):
        direct = np.sin(phases)**(2*n) @ weights
        interval = moment(series, n, 1e-12)
        assert interval.low <= direct <= interval.high

    counts = tally(launch(load_sphere(1), 2, step=0.05, conversion=0.7))
    error = 1e-7
    for _ in range(30):
        perturbed = Counts(*(tuple(np.asarray(seq) + rng.uniform(-error, error, len(seq)))
                             for seq in (counts.clock, counts.parity)))
        out = infer(perturbed, error)
        assert out.coupling.low <= 2 / 0.7 <= out.coupling.high
        assert out.exposure.low <= 0.7 * 0.05 <= out.exposure.high
