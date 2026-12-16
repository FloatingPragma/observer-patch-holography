"""Retaining independent marginals is essential to the finite first law."""

import json
from itertools import product
from math import prod
import numpy as np
from . import sign_entropy as s


def test_local_first_law_and_price_budget():
    report = s.receipt()
    stored = json.loads(s.OUT.read_text())
    f = [0, 0, 1, 1, 0, 0]
    r = [0, 0.5, 0.5, 0.5, 0.5, 0]
    for arm, profile in zip(
        ("F", "R", "V", "N"), (f, r, [0] * 6, [0] * 6), strict=True
    ):
        for count, row in enumerate(report["steady"][arm]):
            score = s.GAIN * np.array(profile) * s.C
            assert np.max(abs(row["site_entropy"] - score)) < s.C**3 + 1e-14
            assert abs(sum(row["entropy_change"]) - score.sum() / 2) < 5 * s.C**3 / 2
            assert (
                np.max(
                    abs(
                        np.subtract(
                            row["entropy_change"],
                            stored["steady"][arm][count]["entropy_change"],
                        )
                    )
                )
                < 1e-14
            )


def test_joint_price_is_different():
    data = s.certificate()
    assert data == [7, 3, 3, 1, 3, 1, 1, 1]
    # The complement leaves each marginal unchanged. In the joint distribution
    # every sign character contributes, so this slope is nonzero.
    assert sum((-1) ** i.bit_count() for i in range(8)) == 0
    assert (
        abs(
            sum((-1) ** i.bit_count() * np.log(m) for i, m in enumerate(data))
            - np.log(7 / 27)
        )
        < 1e-13
    )
    assert [
        d
        for d in product(range(1, 8), range(1, 4), range(1, 4), range(1, 4))
        if 7 * prod(d[1:]) == 27 * d[0]
    ] == [(7, 3, 3, 3)]


def test_pressure_correction():
    a, b = s.moving()
    assert a["odd"] == b["odd"] == [0.25, 0.5]
    assert a["entropy"] == b["entropy"]
    assert (a["q"], a["pressure"]) == (1.5, 0.75)
    assert (b["q"], b["pressure"]) == (0.5, -0.25)
    assert b["home"][1] - a["home"][1] > 0.0309
    # Infer a moving exchange change from the two observed rates, dropping
    # the common offset but retaining pressure.
    raw = np.subtract(b["home"], a["home"])
    re, im = np.linalg.solve([s.meter(z, 0)[1] for z in (1, -3)], raw)
    assert abs(2 * (im - re) + 1) < 1e-12
    assert abs(2 * (im - re) / 3 + 1) > 0.66


def test_recording_both_signs_on_one_copy_changes_the_result():
    n = s.nb
    p = n.P[1]
    q = n.pull(n.B, n.P[0])
    ops = np.stack([x @ y @ x for x in (n.ID - p, p) for y in (n.ID - q, q)])
    blank = ops.trace(axis1=1, axis2=2).real / 20
    d = s.launch_directions()["F"]
    delta = np.einsum("aij,ji->a", ops, d).real
    assert np.array_equal(blank * 40, [19, 9, 9, 3])
    assert abs(np.vdot(p, d)) + abs(np.vdot(q, d)) < 1e-12
    assert abs(delta[1] + delta[3] + 5) < 1e-12
    assert abs(-np.dot(np.log(blank), delta) + 5 * np.log(19 / 9)) < 1e-12
