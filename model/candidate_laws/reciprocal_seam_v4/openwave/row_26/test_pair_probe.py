"""A direct tag-colour evolution and its source and gain controls."""

import json
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import expm_multiply
from . import pair_probe as pair


def test_independent_generator_with_tilted_colours():
    for sheet in pair.registration().values():
        for sites in ((2, 4), (3, 5)):
            length, orth, same, d = list(pair.returns(sheet, sites))[-1]
            assert np.max(abs(same - orth - d)) < 1e-13
            # A coherent pair (12 + i 21)/sqrt(2) has zero swap mean.
            # A relative phase pi/3 instead gives swap mean 1/2.
            s, _, x, lab = pair.open_guide(sheet, sites, (1, 2))
            v = np.arange(1, 21) * (1j ** np.arange(20))
            v = v / np.linalg.norm(v)
            left = x @ v
            right = left.copy()
            right[:] = 0
            keys = {tuple(w): i for i, w in enumerate(lab)}
            right[[keys[(*w, 2, 1)] for w in pair.WORDS]] = v
            states = (
                left[:, None] + right[:, None] * np.array([1j, np.exp(1j * np.pi / 3)])
            ) / np.sqrt(2)
            legs = [csr_matrix(-1j * s._generator(layer)) for layer in s.layers]
            assert len(legs) == length
            for leg in legs * 4:
                states = expm_multiply(leg, states)
            home = np.isin(lab[:, -2:], [1, 2]).all(axis=1)
            expected = [np.vdot(v, (orth + t * d) @ v).real for t in (0, 0.5)]
            assert np.max(abs((abs(states[home]) ** 2).sum(axis=0) - expected)) < 1e-12


def test_orientation_and_calibrated_signal():
    actual = pair.receipt()
    saved = json.loads(pair.OUT.read_text())
    for k, rows in actual["guides"].items():
        sensitivity = np.array(
            [[r["arms"][v]["spread_in_C"] for v in ("N", "V")] for r in rows]
        )
        assert abs(np.linalg.det(sensitivity)) > 5e-7
        for i, r in enumerate(rows):
            assert r["amplification"] < 11.34
            assert (
                r["active_by_period"][:2] == [False, False]
                and r["active_by_period"][-1]
            )
            a = r["arms"]
            assert a["F"]["spread_in_C"] > 0.023 and a["R"]["spread_in_C"] < -0.009
            assert abs(a["N"]["spread_in_C"]) > 0.0005
            shift = pair.C * (
                a["F"]["same_minus_test_in_C"] - a["R"]["same_minus_test_in_C"]
            )
            if k == "1235":
                assert shift > 0.0000925
            else:
                assert abs(shift) < 1e-15
            for key, c in a.items():
                np.testing.assert_allclose(
                    c["low_high"],
                    saved["guides"][k][i]["arms"][key]["low_high"],
                    atol=1e-13,
                    rtol=0,
                )
                for u, v, w in c["low_high"]:
                    assert abs((w - u) / (v - u) - r["xi"]) < 1e-12
                    assert 0 < min(u, v, w) <= max(u, v, w) < 1


def test_isospectral_pairs_keep_the_shift_and_bearing():
    from .shared_source import isospectral

    # Shift the blank separately for F and R. Each pair now has equal spectra
    # but retains its exact matched difference, hence every linear rate change.
    directions = pair.launch_directions()
    arms = {k: isospectral(pair.C * directions[k]) for k in ("F", "R")}
    for low, high in arms.values():
        np.testing.assert_allclose(
            np.linalg.eigvalsh(low), np.linalg.eigvalsh(high), rtol=0, atol=1e-13
        )

    saved = json.loads(pair.OUT.read_text())["guides"]
    for guide, sheet in pair.registration().items():
        for row in saved[guide]:
            sites = tuple(row["sites"])
            _, orth, same, cross = list(pair.returns(sheet, sites))[-1]
            # Propagate the actual port rays independently of the overlap ratio.
            probe = pair.oriented(sheet, sites, row["ports"])
            shifts = {}
            for k, states in arms.items():
                rates = np.array(
                    [[np.vdot(s, e).real for e in (orth, same, probe)] for s in states]
                )
                p0, p1, p = rates.T
                gain = p1 - p0
                assert np.min(abs(gain)) > 0.00067
                np.testing.assert_allclose(
                    (p - p0) / gain, row["xi"], atol=1e-12, rtol=0
                )
                assert (
                    abs(gain[1] - gain[0] - pair.C * row["arms"][k]["spread_in_C"])
                    < 1e-13
                )
                assert (
                    abs(gain[1] - gain[0] - np.vdot(states[1] - states[0], cross))
                    < 1e-13
                )
                shifts[k] = (p1[1] - p[1]) - (p1[0] - p[0])
            target = {(2, 4): 0.000160023, (3, 5): 0.000159902}
            expected = target[sites] if guide == "1235" else 0
            assert abs(shifts["F"] - shifts["R"] - expected) < (
                5e-10 if expected else 1e-13
            )
