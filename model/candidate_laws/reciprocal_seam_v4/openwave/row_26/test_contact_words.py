"""Independent contact, history and capacity checks for the colour comparison."""

import json
from itertools import product
from math import log, pi

import numpy as np

from . import contact_words as c
from .history_check import compare


def test_archive_and_records():
    saved = json.loads(c.OUT.read_bytes())
    compare(
        c.read(),
        saved,
        (
            "words",
            "slopes",
            "unscaled",
            "one_percent",
            "changes",
            "signed_hit",
            "odd",
            "pooled_slope",
            "score",
        ),
    )
    assert c.m.t.src.shared_relays.check_actions(saved["chart"], 0, 5) == 243
    assert (
        saved["geometric_area"]
        is saved["proper_volume"]
        is saved["gravitational_strength"]
        is None
    )
    for name, q in zip(
        ("U", "X", "Y", "plus", "minus", "unread"), (0, 7, 6, 2, 3, 2.5), strict=True
    ):
        case = saved["cases"][name]
        assert case["score"] == round(q * c.UNIT)
        value = log(2) * (q - 13 / 3) / 52
        assert abs(case["pooled_slope"][0][0] / c.UNIT - value) < 1e-10


def test_pair_effects_and_control_on_timing():
    # Pointwise in the basis. The two ordered mismatch bins become
    # equiprobable after a fair reversal. Coherences are unrestricted.
    eye = np.eye(9)
    for angle in (0, pi / 2, -pi / 2, pi):
        time, across = c.effects(angle)
        swap = np.sin(angle / 2) ** 2
        for k, axes in enumerate(np.array(list(c.m.settings())).reshape(4, 3, 3, 3)):
            same = sum(np.kron(x, x) for x in axes)
            for hand in range(2):
                assert abs(time[k, hand].sum(axis=(0, 1)) - eye).max() < 1e-13
                assert abs(across[k, hand].sum(axis=(0, 1)) - eye).max() < 1e-13
                for x, axis in enumerate(axes):
                    both = np.kron(axis, axis)
                    different = np.kron(axis, np.eye(3) - axis)
                    assert (
                        abs(
                            time[k, hand, x]
                            - [both, swap * different, (1 - swap) * different]
                        ).max()
                        < 1e-13
                    )
                yes = across[k, hand, :, 1].sum(axis=0)
                assert abs(yes @ yes - yes).max() < 1e-13
            ordered = across[k].sum(axis=1).mean(axis=0)
            assert (
                abs(ordered - [same, (eye - same) / 2, (eye - same) / 2]).max() < 1e-13
            )
            assert (
                abs(time[k, 0, :, 1].sum(axis=0) - 2 * swap * ordered[1]).max() < 1e-13
            )
        assert (
            abs(
                time[:, :, :, 1].sum(axis=2).mean(axis=(0, 1))
                - swap * (eye + c.ODD) / 2
            ).max()
            < 1e-13
        )
    # Equality of a score does not make the full measurements equivalent.
    assert abs(c.effects()[0, 0, 0] - c.effects()[1, 0, 0]).max() > 0.49


def test_arbitrary_correlations_at_two_contacts():
    # Four parties. Fifth is an independent wait. Sum conditional derivatives
    # of the actual 81-label record, rather than assuming independent trials.
    rng = np.random.default_rng(2026120113)
    v = rng.normal(size=81) + 1j * rng.normal(size=81)
    v = v.reshape(9, 9) / np.linalg.norm(v)
    p = sum(np.vdot(v, w).real for w in (c.ODD @ v, v @ c.ODD.T))
    for candidate in c.effects():
        total = 0
        for (a, b), (j, k) in product(
            product(range(4), repeat=2), product(range(2), repeat=2)
        ):
            left = candidate[a, j].reshape(9, 9, 9)
            right = candidate[b, k].reshape(9, 9, 9)
            probs = np.einsum(
                "jab,kcd,bd,ac->jk", left, right, v, v.conj(), optimize=True
            ).real
            assert abs(probs.sum() - 1) < 1e-12 and probs.min() > -1e-13
            coarse = np.zeros((6, 9))
            for label in range(9):
                coarse[2 * (label // 3) + (label % 3 == 1), label] = 1
            blank = coarse @ np.full((9, 9), 1 / 81) @ coarse.T
            bulk = coarse @ probs @ coarse.T
            total -= ((bulk - blank) * np.log(blank)).sum() / 64
        assert abs(total - log(2) * (p - 2 / 3) / 4) < 1e-12


def test_finite_register_and_slope_at_blank():
    meters = c.effects()
    ref = c.probabilities(np.eye(9)[None] / 9, meters)
    _, layers = c.m.t.src.inputs()
    inputs = dict(c.prepare())
    for name in ("plus", "minus", "unread", "X", "Y"):
        pairs = c.release(inputs[name], layers, 2)
        table = c.probabilities(pairs, meters)
        predicted = c.slopes(table, ref)
        for t in (0.01, 1):
            r = c.readings((1 - t) * ref + t * table)
            assert np.all(r[:, :, 2] <= r[:, :, 3] + 2e-13)
            assert np.all(r[:, :, 1] + r[:, :, 3] <= log(9) + 2e-13)
        dx = 1e-5 * (table - ref)
        fd = (c.readings(ref + dx) - c.readings(ref - dx)) / (2e-5)
        assert abs(fd[:, :, 1:3] - predicted).max() < 1e-9
        assert abs(fd[:, :, 3] - predicted[:, :, 1]).max() < 1e-9
