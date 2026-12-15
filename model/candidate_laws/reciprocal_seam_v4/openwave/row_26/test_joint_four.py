"""A fourth-register prediction from the same fixed 31-ray preparation."""

from itertools import combinations
import json

import numpy as np
import pytest

from . import joint_regions as r, one_visit

EYE = np.eye(81)
SECTORS = [p for _, p in r.sector(4)]
SIGNS = {(i, j): (EYE - EYE[x]) / 2 for (i, j), x in r.swaps(4).items()}
C = sum(SIGNS.values())
D = (
    sum(SIGNS[a] @ SIGNS[b] for a, b in combinations(SIGNS, 2) if set(a).isdisjoint(b))
    / 3
)
ALT = SECTORS[3] / 3


def close(a, b, tol=3e-13):
    np.testing.assert_allclose(a, b, atol=tol, rtol=0)


def fourth_moment():
    """Split the symmetric sector by colour counts and all-equal coherences."""
    words = np.indices((3,) * 4).reshape(4, -1)
    masks = []
    for size in (1, 4, 6, 12):
        p = np.zeros_like(EYE)
        for i in range(5):
            for j in range(5 - i):
                v = ((words == 0).sum(0) == i) & ((words == 1).sum(0) == j)
                if v.sum() == size:
                    p += np.outer(v, v) / size
        masks.append(p)
    same = np.diag(masks[0])
    common = np.outer(same, same) / 3
    return [
        (1 / 10, common),
        (7 / 120, masks[0] - common),
        (1 / 18, masks[1]),
        (1 / 12, masks[2]),
        (1 / 15, masks[3]),
    ]


def prediction(q):
    z = 10 + 16 * q + q * q
    d = (2 * q + q * q) / z
    a, b, c = np.array([10, 16 * q, q * q]) / z
    levels = np.array([a - b / 2 + d, 1.5 * b - 3 * d, 2 * (d - c), 3 * c]) / [
        15,
        45,
        12,
        9,
    ]
    per_label = sum(x * p for x, p in zip(levels, SECTORS, strict=True))
    h = 2 * (1 - q) * (5 - 2 * q) / z
    residual = np.zeros_like(EYE)
    for eig, proj in fourth_moment():
        shift = h * (eig - 1 / 15)
        per_label += shift * proj
        residual -= np.log1p(shift / levels[0]) * proj
    x, y, zeta = np.log(levels[0] / levels[1:])
    scalar = x * C / 2 + (2 * y - 3 * x) * D + (3 * zeta - 3 * x - 2 * y) * ALT
    return per_label, scalar, residual


def test_design_fourth_moment_and_pair_prediction():
    assert len(list(r.rays())) == 31
    actual = sum(
        weight * r.power(np.outer(ray, ray.conj()), 4) for ray, weight in r.rays()
    )
    blocks = fourth_moment()
    close(sum(p for _, p in blocks), SECTORS[0])
    close(sum(value * p for value, p in blocks), actual)
    close([np.trace(p) for _, p in blocks], [1, 2, 6, 3, 3])
    receipt = json.loads(r.OUT.read_bytes())
    p = receipt["sector_probabilities"]["2"][1] / receipt["denominator"]
    q = r.read_scale(p)[0]
    close(q, 0.5)
    rho, _, _ = prediction(q)
    for ids in combinations(range(6), 4):
        close(r.marginal(r.prepare(6), ids), rho)
    close(
        np.linalg.eigvalsh(1095 * rho),
        np.sort(
            np.repeat([37, 27, 79 / 3, 33, 29, 11, 10, 5], [1, 2, 6, 3, 3, 45, 12, 9])
        ),
    )
    close(np.trace(D @ rho), 5 / 73)


@pytest.mark.parametrize("q", [0.125, 0.5, 0.9])
def test_full_logarithm(q):
    rho, scalar, extra = prediction(q)
    close(rho, r.prepare(4, q))
    p, v = np.linalg.eigh(rho)
    scale = np.trace(SECTORS[0] @ rho) / 15
    close((v * (-np.log(p / scale))) @ v.T, scalar + extra, 3e-12)
    close(D, SECTORS[2] / 2 + SECTORS[3] / 3)


def local(array, operators):
    # Product Born probabilities or dual readout weights, with independent basis choices.
    return np.einsum(
        "pji,qlk,rnm,svu,ikmujlnv->pqrs",
        *[operators] * 4,
        array.reshape((3,) * 8),
        optimize=True,
    ).real


def test_local_detector_and_two_variations_invisible_on_all_triples():
    rho, scalar, extra = prediction(0.5)
    projectors = np.array(
        [np.outer(v, v.conj()) for b in one_visit.bases() for v in b.T]
    )
    scores = local(extra, 4 * projectors - np.eye(3))
    assert scores.shape == (12,) * 4
    assert abs(scores).max() < 625 * np.log(37 / 29)
    assert local(rho, projectors / 4).min() > 0
    close(local(rho, projectors / 4).sum(), 1)
    # For every input, including complex coherences, reconstruct the full observable.
    reconstructed = np.einsum(
        "pij,qkl,rmn,suv,pqrs->ikmujlnv", *[projectors / 4] * 4, scores, optimize=True
    )
    close(reconstructed.reshape(81, 81), extra)
    invisible = np.zeros_like(EYE)
    invisible[0, 40] = invisible[40, 0] = 1
    central = SECTORS[0] / 15 - SECTORS[1] / 15 + SECTORS[2] / 6
    for delta, expected in [(invisible, 0), (central, 1)]:
        for i in range(4):
            close(np.trace(delta.reshape((3,) * 8), axis1=i, axis2=i + 4), 0)
        close(np.trace(delta @ D), expected)
        close(np.sum(local(delta, projectors / 4) * scores), np.trace(delta @ extra))

        def entropy(t):
            p = np.linalg.eigvalsh(rho + t * delta)
            assert p.min() > 0
            return -np.log(p) @ p

        h = 2**-18
        close(
            (entropy(h) - entropy(-h)) / (2 * h),
            np.trace(delta @ (scalar + extra)),
            1e-8,
        )
    close(np.trace(invisible @ scalar), 0)
    close(np.trace(invisible @ extra), 2 * np.log(27 / 37) / 3)
    close(np.trace(central @ scalar), np.log(11**3 / (29 * 10**2)))
