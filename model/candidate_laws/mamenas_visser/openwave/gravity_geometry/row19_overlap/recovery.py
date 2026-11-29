"""Finite recovery of the same observer pair, and conditioning on a live external line."""

import json
import math

import numpy as np
from scipy.optimize import linprog

from workspace import HERE, result
from overlap import score
from work import PAIRS, REVERSE, T, EPS, HELD, bank, coefficients

COARSE = np.array([2 * (a != 0) + (b != 1) for a, b in PAIRS])
REF = np.array([1, 1, 1, 3]) / 6
MOD = score(REF.reshape(2, 2)).ravel()
SLOPE = math.log(3) / 3


def group(p, groups):
    return np.bincount(groups, weights=p)


def kl(p, q):
    return np.sum(p * np.log(p / q))


def optimal(two, groups):
    """A single stochastic decoder, including all maps which change the old coarse outcome."""
    c = max(groups) + 1
    f = 6
    size = c * f + 2 * f + 1
    a = []
    rhs = []
    eq = []
    for i in range(c):
        row = np.zeros(size)
        row[f * i : f * i + f] = 1
        eq.append(row)
    for t, p in enumerate(two):
        m = group(p, groups)
        for j in range(f):
            for s in (-1, 1):
                row = np.zeros(size)
                row[j : c * f : f] = s * m
                row[c * f + t * f + j] = -1
                a.append(row)
                rhs.append(s * p[j])
        row = np.zeros(size)
        row[c * f + t * f : c * f + (t + 1) * f] = 0.5
        row[-1] = -1
        a.append(row)
        rhs.append(0)
    obj = np.zeros(size)
    obj[-1] = 1
    answer = linprog(
        obj,
        A_ub=a,
        b_ub=rhs,
        A_eq=eq,
        b_eq=np.ones(c),
        bounds=(0, None),
        method="highs",
    )
    assert answer.success
    return answer.fun


def recover(hist):
    size = sum(hist)
    p = hist / size
    groups = np.array(
        [COARSE[j] if COARSE[j] != 3 or not REVERSE[j] else 4 for j in range(6)]
    )
    per = []
    for ix in (COARSE, groups, np.arange(6)):
        mass = group(p, ix)
        base = group(np.ones(6) / 6, ix)
        predicted = np.array([mass[k] / np.count_nonzero(ix == k) for k in ix])
        per.append(
            dict(
                frequencies=mass.tolist(),
                fine_recovery_tv=float(np.sum(abs(predicted - p)) / 2),
                relative_entropy_lost=float(kl(p, np.ones(6) / 6) - kl(mass, base)),
                negative_log_reference_mean=float(-mass @ np.log(base)),
            )
        )
    return per


def native_line(rng):
    e = (4, 5)
    _, _, _, cond = coefficients(((0, 5), (1, 5)), e, 0, rng)
    full = bank(np.ones(6) / 6, cond, rng)
    by_line = full.sum(axis=(1, 2))
    # A registered choice of one of three origins for naming x,y,z on each fresh trial.
    # The cyclic origin is common to both observers. Select it independently of the meter.
    final = np.zeros((3, 4), np.int64)
    parity = np.zeros((3, 2), np.int64)
    for i, (a, b) in enumerate(PAIRS):
        for line, n in enumerate(by_line[i]):
            rotations = rng.multinomial(n, [1 / 3] * 3)
            for r, count in enumerate(rotations):
                key = 2 * ((a + r) % 3 != 0) + ((b + r) % 3 != 1)
                final[line, key] += count
            parity[line, int(REVERSE[i])] += n
    analytic_line = cond.sum(axis=(1, 2))
    rows = []
    mean = 0.0
    mutual = 0.0
    info_lost = 0.0
    for j in range(3):
        fine = analytic_line[:, j] / analytic_line[:, j].sum()
        u = fine[REVERSE].sum() - 0.5
        # Twirling makes each of the three unlike pairs of either orientation equiprobable.
        fine = np.ones(6) / 6 + u * T
        p = group(fine, COARSE)
        n = final[j].sum()
        obs = final[j] / n
        low = math.sqrt(math.log(2 * 6 / 0.01) / (2 * n))
        drift = (obs - REF) @ MOD
        assert abs(drift - u * SLOPE) < np.ptp(MOD) * low
        delta = parity[j, 1] / n - 0.5
        assert abs(delta - u) < low
        prob = analytic_line[:, j].sum() / 6
        mean += prob * u * SLOPE
        mutual += prob * kl(p, REF)
        info_lost += prob * (kl(fine, np.ones(6) / 6) - kl(p, REF))
        rows.append(
            dict(
                line=j - 1,
                probability=prob,
                law_reverse_excess=u,
                estimated_reverse_excess=delta,
                excess_99=[delta - low, delta + low],
                born_modular_contrast=u * SLOPE,
                held_modular_contrast=drift,
                modular_99=[drift - low * np.ptp(MOD), drift + low * np.ptp(MOD)],
            )
        )
    assert abs(mean) < 1e-15
    return dict(
        conditional=rows,
        word_integrated_mean=mean,
        held_pair_orientation=parity.tolist(),
        held_coarse_cells=final.tolist(),
        mutual_information_nats=mutual,
        fine_vs_coarse_information_loss_nats=info_lost,
        enrollment="All three outcomes of the third-port spectrometer from the same unbiased native-heralded source.",
    )


def run():
    raw = json.loads((HERE.parent / "heralded-balance.json").read_text())
    banks = raw["direct"]
    fine = [
        np.array(
            [
                np.asarray(bank["terminal_detections_by_word"])[:, a, b].sum()
                for a, b in PAIRS
            ]
        )
        for bank in banks
    ]
    # Five letters are enough: split the multi-completion bin into its reverse member
    # and two forward members. The latter are conditionally equiprobable for every t.
    refined = np.array(
        [COARSE[j] if COARSE[j] != 3 or not REVERSE[j] else 4 for j in range(6)]
    )
    exact = [np.ones(6) / 6 + s * EPS * T for s in (-1, 1)]
    analytic = []
    for ix in [COARSE, refined, np.arange(6)]:
        m = group(np.ones(6) / 6, ix)
        slope = -group(T, ix) @ np.log(m)
        gap = optimal(exact, ix)
        losses = [kl(p, np.ones(6) / 6) - kl(group(p, ix), m) for p in exact]
        analytic.append(
            dict(
                register_sources=ix.tolist(),
                minimax_TV=float(gap),
                entropy_slope=slope,
                information_loss_at_minus_plus=losses,
            )
        )
    np.testing.assert_allclose(
        [d["minimax_TV"] for d in analytic], [4 * EPS / 9, 0, 0], atol=2e-12
    )
    np.testing.assert_allclose(
        [d["entropy_slope"] for d in analytic],
        [SLOPE, 2 * math.log(2) / 3, 0],
        atol=2e-12,
    )
    measured = [recover(x) for x in fine]
    # Bound TV errors via total variation of the fine empirical distribution:
    # 2^6 subsets of six words and three banks; |TV(p,Dp)-TV(q,Dq)|≤2 TV(p,q).
    bounds = [2 * math.sqrt(math.log(2 * 64 * 3 / 0.01) / (2 * v.sum())) for v in fine]
    for k, b in enumerate(measured):
        for j, row in enumerate(b):
            true = 0.0 if k == 0 else analytic[j]["minimax_TV"]
            assert abs(row["fine_recovery_tv"] - true) <= bounds[k]
    return dict(
        fine_pair_order=PAIRS,
        t=EPS,
        analytic=analytic,
        fine_held_counts=[v.tolist() for v in fine],
        empirical=measured,
        simultaneous_99_TV_halfwidth=bounds,
        native_spectrometer=native_line(np.random.default_rng(190039991)),
        signed_held_trials=HELD,
    )


if __name__ == "__main__":
    result("row19_overlap/recovery", run())
