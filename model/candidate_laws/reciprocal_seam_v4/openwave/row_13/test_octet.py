"""Check the two-sided test on integer tensors and certify the rounded banks."""

from itertools import product
import json
from pathlib import Path

import numpy as np
import sympy as sp

from . import octet as m
from ..row_14.test_fragment_shape import certify
from ...research.repair_geometry import colour
from ...runner import check

SAVED = json.loads(Path(m.__file__).with_suffix(".json").read_bytes())


def test_replay():
    check(m.read(), SAVED)


def test_factor_and_measurements():
    # Coordinates are (row, column) in a 3 by 3 array. D is 3 times the
    # projection to trace zero, followed by transpose on the right.
    axis = np.arange(9).reshape(3, 3).T.ravel()
    tr = np.eye(3, dtype=int).ravel()
    d = 3 * np.eye(9, dtype=int)[axis] - np.outer(tr, tr)
    maps = m.maps()
    odd, even = maps
    alt = odd @ tr
    assert alt @ alt == 6
    assert np.array_equal(alt, [m.determinant(x) for x in product(range(3), repeat=3)])
    assert not (even @ tr).any()
    assert not (even.T @ odd).any()
    flip = np.arange(27).reshape(3, 3, 3).swapaxes(0, 1).ravel()
    np.testing.assert_array_equal(odd[flip], -odd)
    np.testing.assert_array_equal(even[flip], even)
    np.testing.assert_array_equal(odd.T @ odd, 2 * np.eye(9))
    np.testing.assert_array_equal(even.T @ even, 6 * np.eye(9) - 2 * np.outer(tr, tr))

    # These five vectors span exactly the signed orbit, across all 729 words.
    tensors = [a @ d @ b.T for a, b in product(maps, repeat=2)]
    y = np.array([np.outer(alt, alt), *tensors]).reshape(5, -1).T
    np.testing.assert_array_equal(y.T @ y, np.diag([36, 288, 864, 864, 2592]))
    labels, b = colour.products()
    index = (np.asarray(labels) - 1) @ 3 ** np.arange(5, -1, -1)
    assert not np.delete(y, index, axis=0).any()
    np.testing.assert_array_equal(b @ b.T @ y[index], 72 * y[index])
    # Counting the first three names, without a collective octet analyser.
    local = np.array(list(product(range(3), repeat=3)))
    repeated = np.array([len(set(row)) == 2 for row in local])
    keep = y[np.repeat(repeated, 27)]
    np.testing.assert_array_equal(keep.T @ keep, np.diag([0, 216, 648, 648, 1944]))
    # Common Fourier rotation preserves the two-each condition. Each product
    # of determinants gets the same phase det(F)^2 = -1.
    words = np.array(list(product(range(3), repeat=6)))
    phase = np.exp(2j * np.pi / 3)
    rotated = phase ** ((words @ (np.asarray(labels) - 1).T) % 3) @ y[index] / 27
    np.testing.assert_allclose(rotated, -y, atol=4e-14, rtol=0)
    initial = colour.camera.camera.singlet(((0, 1), (2, 3), (4, 5)))
    start = np.array([initial.get(w, 0) for w in labels])
    np.testing.assert_array_equal(b @ b.T @ start, 72 * start)
    # Independent random splits give determinant probability 1/5.
    assert np.trace(b.T @ b) == 5 * 72
    for k in range(5):
        perm = colour.action(labels, k, k + 1)
        np.testing.assert_array_equal(b @ b.T @ y[index][perm], 72 * y[index][perm])

    readers = list(m.basis())
    for j, a in enumerate(tensors):
        x = a / np.linalg.norm(a)
        for setting in (0, 1):
            left = readers[2 * (j // 2) + setting][0]
            right = readers[2 * (j % 2) + setting][1]
            np.testing.assert_allclose(
                left.T @ x @ right, np.eye(8) / np.sqrt(8), atol=2e-15
            )
            # The readings exhaust the norm on the corresponding branch.
            np.testing.assert_allclose(left @ right.T / np.sqrt(8), x, atol=2e-15)
    # Agreement projectors for the two questions intersect in exactly one line.
    probes = []
    for u, _ in readers[:2]:
        probes.append(np.column_stack([np.kron(t, t) for t in u.T]))
    x, y = probes
    np.testing.assert_allclose(x.T @ y, np.ones((8, 8)) / 8, atol=2e-15)
    np.testing.assert_allclose(x.sum(1), y.sum(1), atol=2e-15)


def test_separable_overlap():
    words = np.array(list(product(range(3), repeat=3)))
    counts = np.array([np.bincount(w, minlength=3) for w in words])
    fourier = np.exp(2j * np.pi * ((words @ words.T) % 3) / 3) / np.sqrt(27)
    groups = [(counts == labels).all(1) for labels in np.unique(counts, axis=0)]
    assert sorted(int(g.sum()) for g in groups) == [1] * 3 + [3] * 6 + [6]
    for a in groups:
        if a.sum() != 3:
            continue
        for b in groups:
            sub = fourier[a][:, b]
            assert np.linalg.norm(sub, 2) < 1 / np.sqrt(3) + 1e-14
            if b.sum() == 6:
                np.testing.assert_allclose(
                    27 * sub @ sub.conj().T, 9 * np.eye(3) - 3, atol=1e-14
                )
    # Copying the common octet digit preserves the total sharp counts and
    # first-pair signs but changes the complementary count distribution.
    left, right = next(m.basis())
    match = ((counts[:, None] + counts[None, :]) == 2).all(2)
    for operation, predicted in [(np.eye(27), 1), (fourier, 13 / 72)]:
        x = abs(operation @ left) ** 2
        y = abs(operation @ right) ** 2
        assert abs((x @ y.T)[match].sum() / 8 - predicted) < 1e-14


def test_sweep_bounds():
    n, p = sp.eye(6)[:, :3], sp.eye(6)[:, 3:]
    for key, result in SAVED["series"].items():
        t, b, a = int(key), result["banks"], result["limits"]
        if t == 20:
            certify(b["price"], 660_000)
            certify(b["determinant_price"], 370_000)
        if 52 <= t <= 76:
            certify(b["octet"], 6_630_000_000)
            certify(b["compact"], 1_550_000_000)
            certify(b["price"], 120_000)
            certify(b["determinant_price"], 50_000)
            certify(b["signed"], 1_441_900_000, n)
            certify([-x for x in b["signed"]], -1_438_400_000, p)
            certify(b["repeat"], 4_970_000_000)
            certify(b["repeat_signed"], 1_081_400_000, n)
            certify([-x for x in b["repeat_signed"]], -1_078_800_000, p)
            certify([-x for x in b["fixed"]], -1_468_500_000, n)
            certify(b["fixed"], 1_507_000_000, p)
        if t == 52:
            assert a["N_signed_given"][0] < a["P_signed_given"][1]
            assert a["N_charge_octet_given"][1] > a["P_charge_octet_given"][0]
        if t == 48:
            assert a["N_signed"][0] < 0.144
        if t == 80:
            assert a["P_signed"][1] > 0.144


def test_same_price_controls():
    chart = SAVED["layers"]
    assert chart[3] == [5] and set(chart[0]) == {0, 4, 8}
    # Exact three active local exchanges. Only the U/vacancy can change site.
    w = np.array([1, 1, 5, 1, 4, 0, 0, 4, 1, 1, 5, 1])
    v = w.copy()
    v[[4, 5]] = w[[5, 4]]
    assert w[5] == w[6] == 0
    for x in [w, v]:
        assert (np.cumsum(np.asarray(m.e.m.Q)[x]) ** 2).sum() == 12
        assert (x[[0, 1, 8, 9]] == 1).all()
    swaps, det = m.e.projection()
    signs = [swaps[0], swaps[3]]
    for sign in signs:
        np.testing.assert_allclose(sign @ det, -det, atol=1e-14)
    flip = np.array([[0, 1], [1, 0]])
    gain = np.kron(3 * np.eye(5) - sum(signs), np.eye(2)) - np.kron(np.eye(5), flip)
    for s in (-1, 1):
        q = (np.eye(5) + s * signs[0]) @ (np.eye(5) + s * signs[1]) / 4
        packed = q - np.outer(det, det) if s == -1 else q
        z = np.linalg.eigh(packed)[1][:, -1]
        assert abs(z @ packed @ z - 1) < 1e-14
        for x in [z, det] if s == -1 else [z]:
            for b in (-1, 1):
                y = np.kron(x, [1, b]) / np.sqrt(2)
                np.testing.assert_allclose(gain @ y, (3 - 2 * s - b) * y, atol=1e-14)
                assert abs((y @ np.kron(x, [1, 0])) ** 2 - 0.5) < 1e-14
