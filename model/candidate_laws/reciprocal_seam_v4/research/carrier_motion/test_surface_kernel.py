"""Checks independent of the spherical transform in the reader."""

import json

import numpy as np

from ..conformal_path import sky
from . import angular_records as instrument
from . import surface_kernel as reader
from .registration import HERE


def test_saved_angular_outputs():
    assert instrument.meta() == json.loads(instrument.META.read_bytes())
    fresh = instrument.read()
    with np.load(instrument.FILE, allow_pickle=False) as saved:
        for key, array in fresh.items():
            assert np.max(abs(saved[key].astype(int) - array)) <= 1
            assert np.min(array) > 0
            assert np.max(array.astype(int).sum(axis=-1)) < instrument.GRID


def test_spectral_identity_and_orientation():
    weights, directions = sky.channels(48)
    weights /= 4 * np.pi
    x = np.array([[0, 0, 0], [0.6, 0, 0], [-0.6, 0, 0], [0, 0.6, 0.2]])
    inner = x @ directions[:, 1:].T
    answers = np.stack([1 + inner, 1 - inner], axis=2)
    q, d, table = reader.integrate(answers, weights)
    assert abs(q - np.sqrt(1 - (x * x).sum(axis=1))).max() < 1e-12
    z = (1 - x @ x.T) / np.outer(q, q)
    assert abs(np.cosh(d) - z).max() < 1e-11
    assert abs(d[1, 2] - 2 * np.log(2)) < 1e-11
    for f, kernels in table.items():
        assert abs(kernels - reader.factor(d, f)).max() < 1e-11
        assert np.linalg.eigvalsh(kernels)[0] > -1e-11
    # Gains may differ by preparation and angle. The conditional
    # reading and reconstructed distances must be unchanged.
    scale = np.arange(1, 1 + inner.size).reshape(inner.shape)
    changed = reader.integrate(answers * scale[:, :, None], weights)
    assert abs(np.cosh(changed[1]) - z).max() < 1e-11


def test_angular_prediction():
    data = reader.run()
    assert data["different_pairs_per_chart"] == 153
    coarse, fine = data["errors"][0], data["errors"][-1]
    assert fine["across_centres"] < 5e-10
    for row in fine["charts"]:
        assert row["conditional_pair_error"] < 9e-10
        assert max(row["spectral_errors"]) < 3.5e-7
    assert min(c["spectral_errors"][-1] for c in coarse["charts"]) > 0.14
    assert data["mispaired_azimuth"]["max_q_change"] < 1e-12
    assert data["mispaired_azimuth"]["max_conditional_error"] > 0.054
    windows = data["current_windows"]["comparisons"]
    assert max(x["max_error"] for x in windows) < 6e-7
    assert windows[0]["wrong_azimuth_error"] > 4.7
    stored = json.loads((HERE / "surface_kernel.json").read_bytes())
    assert stored["angular_sha256"] == data["angular_sha256"]
    assert stored["pair_sha256"] == data["pair_sha256"]
    for a, b in zip(stored["errors"], data["errors"], strict=True):
        for u, v in zip(a["charts"], b["charts"], strict=True):
            assert (
                abs(u["conditional_pair_error"] - v["conditional_pair_error"]) < 1e-11
            )
            assert (
                abs(np.array(u["spectral_errors"]) - v["spectral_errors"]).max() < 1e-10
            )
