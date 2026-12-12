"""Independent pulse products and relative-order checks of the weak comparator."""

import json
from itertools import product

import numpy as np
import pytest

from model.experiments.joined_seam.current_epoch import PAULI, oriented_cell_frames
from model.candidate_laws.reciprocal_seam.openwave.row_01.port_reference import (
    chart as c,
)


def test_receipt():
    assert json.loads(json.dumps(c.run())) == json.loads(
        (c.HERE / "chart.json").read_bytes()
    )


def test_original_frames_and_order():
    # Build directly from the original symbolic coordinates, normalized
    # projectors, and individual pulses, without using chart's quaternions.
    raw = oriented_cell_frames()[1]
    axes = np.array(raw.evalf(), dtype=float).T
    axes /= np.linalg.norm(axes, axis=1)[:, None]
    sigma = np.array(PAULI, dtype=complex)
    projectors = (np.eye(2) + np.einsum("vj,jkl->vkl", axes, sigma)) / 2

    def pulse(p, t):
        return np.eye(2) + np.expm1(-1j * t) * projectors[p]

    vertices = []
    for p in range(12):
        opposite = int(np.argmin(np.linalg.norm(axes + axes[p], axis=1)))
        vertices.append(pulse(opposite, -2 * np.pi / 5) @ pulse(p, 2 * np.pi / 5))
        for sign in (1, -1):
            pair = pulse(opposite, sign * np.pi / 6) @ pulse(p, sign * np.pi / 6)
            assert np.max(abs(pair @ pair @ pair + 1j * sign * np.eye(2))) < c.TOL

    def word(indices):
        result = np.eye(2)
        for p in indices:
            result = vertices[p] @ result
        return result

    compiled, lifts = [], []
    for row in json.loads(c.CERT.read_bytes())[c.WORDS]:
        words = row["vertex_generator_words"]
        lifts.extend(word(w) for w in words)
        selected = word(min(words, key=lambda w: (len(w), w)))
        compiled.extend((selected, selected.conj().T))
    data = json.loads((c.HERE / "chart.json").read_bytes())
    for name, entries in (("lifts", lifts), ("compiler", compiled)):
        values = data["charts"][name]
        for u, (a, b) in zip(entries, values["z_numerators"], strict=True):
            assert abs(-2 * u[0, 0].imag - (a + b * (np.sqrt(5) - 1) / 2)) < c.TOL
        assert np.max(abs(entries[113] + 1j * sigma[2])) < c.TOL
        assert np.max(abs(entries[112] - 1j * sigma[2])) < c.TOL
    direct = np.array([word(w) for n in range(4) for w in product(range(12), repeat=n)])
    for sign in (-1, 1):
        error = np.max(abs(direct + 1j * sign * sigma[2]), axis=(1, 2))
        assert min(error[:157]) > 0.1
        assert sum(error < c.TOL) == 8


def test_retaining_the_path_and_changing_the_shift():
    # A sharp link is translated on each swap. Enumerate every branch
    # using actual shifted positions with no phase representation.
    gate = (1, -1, -1)
    for shifts in ((0, 0, 0), (1, 1, 2), (5, 7, 12), (-5, 5, 0)):
        for r, phase in zip(shifts, gate, strict=True):
            for marked in (False, True):
                amps = {}
                for x, y in product((0, 1), repeat=2):
                    final = x ^ y
                    link = x * r + y * (1 - 2 * x) * r
                    key = final, link, x if marked else None
                    amps[key] = amps.get(key, 0) + (1j * phase) ** x * (-1j) ** y / 2
                assert sum(abs(z) ** 2 for z in amps.values()) == 1
                home = sum(abs(v) ** 2 for k, v in amps.items() if k[0] == 0)
                assert home == (0.5 if marked else (1 + phase) / 2)


def test_misidentified_chart_and_invalid_phase():
    cert = json.loads(c.CERT.read_bytes())
    rows = cert[c.WORDS]
    rows[0]["map"][:2] = rows[0]["map"][1::-1]
    with pytest.raises(ValueError, match="weak covariance"):
        c.classify(c.frames(), rows)
    with pytest.raises(ValueError, match="translation phase"):
        c.apparatus(np.eye(3), [1, 1, 0])


def test_circle_alternatives():
    # A primitive cocharacter has relatively prime integer weights.
    # That is weaker than primitive winding in the determinant quotient.
    from math import gcd

    for colour, upper, lower in ((1, 0, -3), (2, -3, -3), (1, -1, -2)):
        assert gcd(colour, upper, lower) == 1
        assert 3 * colour + upper + lower == 0
    assert (
        max(
            abs(
                np.exp(1j * np.arange(13) * k * np.pi / 6)
                - np.exp(-1j * np.arange(13) * np.pi / 6)
            ).max()
            for k in (-13, -1, 11)
        )
        < c.TOL
    )
