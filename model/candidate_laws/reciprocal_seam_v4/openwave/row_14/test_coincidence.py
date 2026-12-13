"""Independent aperture, calibrated-null and integer tomography checks."""

from pathlib import Path
import json

import numpy as np
import sympy as sp

from ...runner import check
from . import coincidence as m
from .test_fragment_shape import certify


DATA = json.loads(Path(m.__file__).with_suffix(".json").read_bytes())


def test_replay():
    check(m.read(), DATA)


def test_actual_cuts_and_triple_charges():
    (w, _, _, fuel), _, _ = m.e.m.sector(12)
    last, bands, triples = m.geometry(w)
    sites = np.nonzero(w)[1].reshape(-1, 10)
    row = np.arange(len(w))
    field = np.pad(fuel, ((0, 0), (1, 0)))
    for side in (0, 1):
        take = (last == 4 + side) & triples
        right = sites[take, 2:9:3] + 1
        partial = field[row[take, None], right]
        tags = np.diff(partial, axis=1, prepend=0)
        expected = [-1, -1, 2] if not side else [-1, 2, 2]
        assert (np.sort(tags, axis=1) == expected).all()
    # Clip at the last member of the nine, even if the companion is charged.
    x = sites[:, :9].sum(1)
    for r in range(1, 7):
        left = np.maximum(0, (x + 8) // 9 - r)
        right = np.minimum(sites[:, 9], x // 9 + r + 1)
        enclosed = field[row, right] - field[row, left]
        np.testing.assert_array_equal(enclosed, bands[:r].sum(0))


def test_one_encounter():
    # Act with the last contact on arbitrary amplitudes of both determinants.
    data, _, _ = m.e.m.sector(12)
    line, _, _ = m.fragments(data, DATA)
    w = data[0]
    swaps, d = m.e.projection()
    turns = [(np.eye(5) + a - 1j * (np.eye(5) - a)) / 2 for a in swaps]
    for turn in turns[:2] + turns[3:]:
        np.testing.assert_allclose(turn @ d, -1j * d, atol=2e-14)
    split = (w[:, :6] == 1).sum(1) == 3
    amplitudes = (
        np.random.default_rng(14).normal(size=(len(w), 1, 2)) * split[:, None, None]
    )
    x = (d[None, :, None] * amplitudes).astype(complex)
    m.e.m.gate(5, data, turns)(x)
    expected = line[:, :, None] * (line.conj()[:, None, :] @ x)
    np.testing.assert_allclose(x, expected, atol=2e-13)
    assert np.linalg.norm(x - d[None, :, None] * (d @ x)[:, None, :]) > 1


def test_rounded_joint_banks():
    n = sp.eye(3).col_join(sp.zeros(3))
    p = sp.zeros(3).col_join(sp.eye(3))
    for row in DATA["series"].values():
        for name, good, wrong, rate, triples in (
            ("N", n, p, 258_000_000, 62_900_000),
            ("P", p, n, 349_000_000, 103_700_000),
        ):
            item = row[name]
            assert item["wrong_total"] < 1e-24 and item["words"] == 16632
            assert item["erased_floor"] > 0.028
            early, late = item["split_probabilities"]
            assert early < 1e-24 and late > 0.001
            a, b = (item["banks"][key][0] for key in ("all", "triples"))
            certify(a, rate, good)
            certify(b, triples, good)
            certify([-z for z in a], -1, wrong)
        for i, values in enumerate(row["N"]["banks"]["all"][1:]):
            certify([z if i < 3 else -z for z in values], 300_000, n)
        parts = row["N"]["banks"]["triples"][1:]
        for r in (3, 4, 5):
            enclosed = [sum(col) for col in zip(*parts[:r], strict=True)]
            certify(enclosed, 600_000, n)
        a = m.c.f.recover(parts[0])[:3, :3]
        low, _, high = np.linalg.eigvalsh(a)
        assert low < -0.0001 and high > 0.00004
