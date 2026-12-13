"""Replay and independent check of the one-pass comparison and its limiting sweep."""

import json
from pathlib import Path

import numpy as np
import pytest

from ...runner import check
from . import one_filter as one

p = one.p


def test_twenty_sweeps():
    raw = json.loads(Path(one.__file__).with_suffix(".json").read_bytes())
    check(one.read(), raw)
    assert raw["original_overlap"] < 1.3e-9
    probes = np.array(raw["pass_probes"])
    p.verify(probes, False, one.SUCCESS)
    p.verify(probes, True, 990000)
    with pytest.raises(AssertionError):
        p.verify(probes, False, 972000)
    for name, item in raw["worst"].items():
        p.verify(np.array(item["probes"]), p.LIMITS[name][0], one.LIMITS[name])
    # The tighter three-pass price and original tag-return guarantee both fail.
    assert raw["worst"]["visited"]["count"] == 12
    assert 32 * raw["worst"]["visited"]["rate"] > 2.763
    assert raw["worst"]["return_after_even"]["rate"] < 0.302


def test_preparation_and_clock():
    data, launch = p.layout()
    a = p.prepare(data, launch)[0]
    step = p.advance(data)
    b = a.copy()
    for j in range(4):
        step(b, j)
    b *= np.exp(1.82j)
    y = (a + b) / 2
    u, s, v = np.linalg.svd(y, full_matrices=False)
    corrected = (v.conj().T * (np.sqrt(0.971) / s)) @ v
    assert np.linalg.norm(corrected, ord=2) < 1
    frame = u @ v
    np.testing.assert_allclose(
        y @ corrected, np.sqrt(0.971) * frame, atol=2e-14, rtol=0
    )
    marked = (a.conj().T @ a + b.conj().T @ b) / 4
    np.testing.assert_allclose(marked, np.eye(6) / 2, atol=2e-14, rtol=0)
    assert np.linalg.norm((a - b) / 2, ord=2) ** 2 < 0.029

    # Independently reconstruct the cost at counts 12…15 from cut magnitudes
    # and squared differences with the signed swap on each scheduled link.
    for n in range(12):
        step(frame, n)
    w, stride, codes, cuts = data
    rank = np.cumsum(w == 1, axis=1)
    turns, _ = p.e.projection()
    price = np.zeros((6, 6), dtype=complex)
    for n, layer in enumerate(p.LAYERS):
        a = frame.reshape(-1, 5, 6)
        price += frame.conj().T @ (
            frame * np.repeat(np.sum(cuts**2, axis=1) / 108, 5)[:, None]
        )
        for j in layer:
            ix = codes.searchsorted(
                codes + (w[:, j + 1] - w[:, j]) * (stride[j] - stride[j + 1])
            )
            swap = a[ix]
            both = (w[:, j] == 1) & (w[:, j + 1] == 1)
            swap[both] = np.asarray(turns)[rank[both, j] - 1] @ a[both]
            odd = (frame - swap.reshape(-1, 6)) / 2
            price += (np.pi / 2) * (odd.conj().T @ odd)
        step(frame, 12 + n)
    assert 2.76418 < np.linalg.eigvalsh(price)[-1] < 2.76419
