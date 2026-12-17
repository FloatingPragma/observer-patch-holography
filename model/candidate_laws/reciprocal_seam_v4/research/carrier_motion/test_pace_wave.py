"""Recompute the measurements and open the held histories independently."""

from copy import deepcopy

import numpy as np
import pytest
from flint import acb, acb_mat, arb, ctx

from . import axis_words as w
from . import pace_track as t
from . import pace_wave as a


def test_all_input_enclosures():
    # Direct exponentiation in the symmetric subspace, projected onto
    # the actual local electric masks from the 140 registered alternatives.
    data = t.load("pace_taps")
    src, sector, _, labels = w.apparatus()
    homes = src["holders"]
    pos = (labels == 1).argmax(1)
    reps = [np.flatnonzero(pos == i)[0] for i in range(7)]
    flux = np.asarray(sector.fluxes)
    cost = (flux**2).sum(1)
    assert np.array_equal(flux, flux[reps][pos])

    def check(x, y):
        assert abs(x - arb(int(y)) / a.SCALE) < arb("2e-13")

    with ctx.workprec(140):
        U = acb_mat(np.eye(7, dtype=int).tolist())
        for layer in sector.layers:
            H = acb_mat(7, 7)
            for i, r in enumerate(reps):
                H[i, i] = acb(0, -arb(int(cost[r])) / 108)
                for g in layer:
                    j = int(pos[sector.swaps[g][r]])
                    H[i, i] -= acb(0, arb.pi() / 4)
                    H[i, j] += acb(0, arb.pi() / 4)
            U = H.exp() * U
        K = [acb_mat(np.eye(7, dtype=int).tolist()), U]
        for i in range(2, max(p["origin"] for p in data["teams"]) + a.SIZE):
            K.append(K[i // 2] * K[i - i // 2])
        for bank in data["teams"]:
            start = bank["origin"]
            assert homes[6] in bank["reference"]
            for k, y in enumerate(bank["baseline"]):
                check(1 - abs(K[k + start][6, 6]) ** 2, y)
            for signal in bank["other"]:
                e = next(
                    i
                    for i, k in enumerate(sector.edges)
                    if set(k) == {signal["home"], signal["peer"]}
                )
                for d, y in zip(bank["offsets"], signal["changed"], strict=True):
                    check(
                        sum(
                            abs(K[start + d][i, 6]) ** 2
                            for i, r in enumerate(reps)
                            if flux[r, e]
                        ),
                        y,
                    )
            lag = bank["pilot_delay"]
            check(
                abs(K[lag + 1][6, 6] + (acb(0, 1) - 1) * U[6, 6] * K[lag][6, 6]) ** 2,
                bank["pilot"],
            )


def test_all_path_probabilities_and_intervention():
    fresh = a.run()
    data = t.load("pace_taps")
    src, _, _, labels = w.apparatus()
    S = (labels == 1) / np.sqrt(20)
    V = S.T @ w.calibrated_period() @ S
    words = t.domain(src)
    assert len(words) == 1351

    # A second, coherent intervention tests cross terms invisible in
    # monitored trajectories. No event on a phase pilot is reused.
    def check(U):
        p = np.linalg.matrix_power(U, 5)[:, 6].copy()
        p[1] *= 1j
        p[4] *= -1
        return abs(np.linalg.matrix_power(U, 4) @ p) ** 2

    for bank, stats in zip(data["teams"], fresh["panels"], strict=True):
        U, _ = a.recover(bank, src["holders"], src["holders"][6])
        assert np.max(abs(a.predict(U, words) - a.predict(V, words))) < 1e-10
        assert abs(a.predict(U, words).sum() - 1) < 1e-10
        np.testing.assert_allclose(check(V), check(U), atol=1e-10, rtol=0)
        assert max(abs(check(V) - check(U.conj()))) > 0.005
        assert (
            stats["minimum_coefficient"] > 0.001
            and stats["held_lottery_max_error"] < 1e-8
        )
        assert stats["least_sample_singular"] > 1
    assert fresh["largest_word_discrepancy"] < 1e-10


def test_scramble_and_loss():
    data = t.load("pace_taps")
    q = data["teams"][0]
    names = data["source"]["holders"]
    missing = deepcopy(q)
    missing["other"].pop()
    with pytest.raises(ValueError, match="cuts"):
        a.recover(missing, names, names[6])
    changed = deepcopy(q)
    changed["other"][0]["changed"].reverse()
    with pytest.raises(ValueError, match="seven-mode"):
        a.recover(changed, names, names[6])
