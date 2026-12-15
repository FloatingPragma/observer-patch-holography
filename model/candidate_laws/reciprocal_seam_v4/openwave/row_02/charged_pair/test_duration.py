"""Cross-check the spectral meter, all neutral placements and both visit orders."""

import json
from pathlib import Path

import numpy as np
import pytest
from scipy.linalg import expm

from ....runner import check
from . import duration as m

DATA = json.loads(Path(m.__file__).with_suffix(".json").read_bytes())


def generators(f, neutral):
    words = m.neutral_seats.WORDS if neutral else [(i, ()) for i in range(8)]
    index = {x: j for j, x in enumerate(words)}
    d = (2*f+3)/72
    for p in (0, 1):
        layer = np.diag([d if i % 2 else -d for i, _ in words])
        for k in range(p, 7, 2):
            order = np.arange(8)
            order[k:k+2] = [k+1, k]
            for j, (i, u) in enumerate(words):
                target = order[i], tuple(sorted(order[list(u)]))
                layer[j, j] += np.pi/4
                layer[j, index[target]] -= np.pi/4
        yield layer


def test_recover_the_line_from_every_rate():
    check(m.read(), DATA)
    assert DATA["electron_rest_energy"] is None
    for row in DATA["panels"]:
        a, b = generators(row["field"], False)
        half = expm(-1j*a)
        u = expm(-1j*b) @ half
        d = (2*row["field"]+3)/72
        assert abs(d-row["half_price"]) < 1.6e-8
        delta = d-row["half_price"]
        v = np.exp(2j*delta)*u
        mean = sum(np.linalg.matrix_power(v, i) for i in range(64))/64
        x = np.linalg.matrix_power(mean, 20)[:, 0]
        for j, expected in enumerate((x, np.exp(1j*d)*half @ x, v @ x)):
            z = (2*np.asarray(row["rates"][j])-1) @ [1, 1j]
            assert max(abs(z-expected)) < 3e-11
        vals, vectors = np.linalg.eig(u)
        j = np.argmin(abs(1-vals))
        low = vectors[:, j]
        obs = row["measured"]
        assert abs(-np.angle(vals[j])/2-obs["clock"]) < 1e-7
        price = low.conj() @ (a+half.conj().T @ b @ half) @ low/2
        assert abs(price-obs["duration"]) < 5e-7
        assert obs["clock"]+4.7e-5 < obs["duration"] < -.00017
        with pytest.raises(ValueError, match="Lost"):
            m.meter(np.full((3, 8, 2), .5), row["gain"], d)


def test_two_counts_on_every_word():
    for row in DATA["panels"]:
        f = row["field"]
        a, b = generators(f, True)
        s = expm(-1j*b) @ expm(-1j*a)
        assert np.linalg.norm(s-m.full_sector(f)) < 1e-10
        d, g = (2*f+3)/72, np.pi/4
        shift = np.hypot(g/2, d)-g/2
        r = (g/2+shift-d)/(g/2)
        ground = np.array([r**((i+1)//2) for i, _ in m.neutral_seats.WORDS])
        assert np.linalg.norm(((a+b)/2) @ ground+shift*ground) < 1e-10
        for first, last in ((a, b), (b, a)):
            unit = expm(-1j*first)
            spectrum = np.linalg.eigvalsh((first+unit.conj().T @ last @ unit)/2)
            assert abs(spectrum[0]+shift) < 1e-10
            assert spectrum[1] > .057
        bare = m.full_sector(f, neutral=False)
        chords = np.linalg.svd(np.eye(280)-bare, compute_uv=False)
        assert sum(chords < .005) == 35
