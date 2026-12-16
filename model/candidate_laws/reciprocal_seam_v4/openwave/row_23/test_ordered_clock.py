"""Replay with actual sector generators and unprobed terminal signs."""

import json

import numpy as np
from scipy.linalg import expm

from ...dynamics import Sector
from . import ordered_clock as oc


def test_exact_matched_residual_and_holdout():
    ref = json.loads(oc.OUT.read_text())
    actual = oc.report()
    for row in ("entry", "manifest", "beta"):
        assert actual[row] == ref[row]
    for row, a in [
        ("blank", actual["blank"]),
        ("control", actual["control"]),
        *actual["matched"].items(),
    ]:
        saved = ref["matched"][row] if row in ref["matched"] else ref[row]
        for field, values in a.items():
            np.testing.assert_allclose(values, saved[field], rtol=0, atol=1e-12)
    for row in actual["matched"].values():
        x, y, z, _ = row["signed"]
        np.testing.assert_allclose(
            [row["Q"], z],
            [24 / 5 - 64 * x - 106 * y, 9 * x + 12 * y],
            rtol=0,
            atol=2e-14,
        )
    assert min(actual["control"]["kicks"]) > 0.1
    assert (
        abs(
            actual["control"]["signed"][2]
            - np.dot([9, 12], actual["control"]["signed"][:2])
        )
        > 0.5
    )


def test_full_generator_and_six_visit_meter():
    sites = [1370901816, 1370901768, 1370899716, 1370899719, 1370899718, 1370899724]
    order = [1, 3, 0, 2, 4]
    guide = Sector(
        [(sites[i], sites[i + 1]) for i in order],
        dict(zip(sites, (4, 0) * 3, strict=True)),
        [-1] * 5,
    )
    assert guide.layers == ((0, 1), (2, 3, 4))
    cuts = [np.eye(20)]
    for t in range(6):
        cuts.append(expm(-1j * guide._generator(guide.layers[t % 2])) @ cuts[-1])
    sign = (np.eye(20) - np.eye(20)[guide.swaps]) / 2
    turn = [expm(-1j * guide._generator([j])) for j in (2, 0)]
    index = [
        oc.n.WORDS.index(tuple(word[guide.owners.index(s)] for s in sites))
        for word in guide.words
    ]

    def rates(rho, steps, links):
        u = cuts[steps]
        return sum(np.trace(e @ u @ rho @ u.conj().T).real for e in sign[list(links)])

    def q(rho):
        # Fresh copies. No intervening measurements in each of the five trials.
        return (
            2 * rates(rho, 1, (2, 4))
            + rates(rho, 2, (0, 1))
            + rates(rho, 3, (2, 4))
            + 2 * rates(rho, 3, (3,))
            + rates(rho, 4, (0, 1))
            + 2 * rates(rho, 5, (2, 4))
        )

    d = oc.cb.launch_directions()
    v, u = oc.directions()
    saved = json.loads(oc.OUT.read_text())["matched"]
    first, second = turn
    for key, change in (("F", d["F"]), ("R", d["R"]), ("U", u), ("V0", v)):
        rho = np.eye(20) / 20 + change[np.ix_(index, index)] / 2048
        kicks = [
            q(g @ rho @ g.conj().T) - q(rho) for g in (first, second, first @ second)
        ]
        np.testing.assert_allclose(kicks, saved[key]["kicks"], rtol=0, atol=1e-13)
        assert abs(7 * kicks[0] + 17 * kicks[1] + 32 * kicks[2]) < 1e-12
        if key in ("F", "R"):
            assert min(kicks) < -0.001 and max(kicks) > 0.001
            wrong = second @ first
            assert abs(q(wrong @ rho @ wrong.conj().T) - q(rho) - kicks[2]) > 0.005
        raw = [
            [
                rates(g @ rho @ g.conj().T, t, (k,))
                for g in (second, np.linalg.matrix_power(second, 3))
            ]
            for t, k in ((1, 2), (1, 3), (2, 1), (4, 1))
        ]
        np.testing.assert_allclose(raw, saved[key]["one_three"], rtol=0, atol=1e-13)
    np.testing.assert_allclose(
        np.array(saved["V0"]["signed"]) * 2048, [0, 0, 0, 2.5], rtol=0, atol=1e-12
    )


def test_modular_control():
    from scipy.linalg import logm

    rho = expm(-oc.n.Q / 8)
    rho /= rho.trace()
    for kick in oc.KICKS:
        moved = kick @ rho @ kick.conj().T
        entropy = np.trace(moved @ (logm(moved) - logm(rho)))
        cost = np.trace((moved - rho) @ oc.n.Q)
        np.testing.assert_allclose(entropy, cost / 8, rtol=0, atol=1e-13)
