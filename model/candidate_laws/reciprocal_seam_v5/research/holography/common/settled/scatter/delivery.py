"""Calibrate the odd price at the entrance and measure it again with the coordinate."""

import json
from functools import cache
from math import asin, log, pi, sqrt

import numpy as np

from ..sky import balls, sky
from . import path
from . import shells as s

SEED = 202612171318
TRIALS = 1 << 13
K = pi / 4
ODD = path.BASIS @ path.BASIS.T
EVEN = (np.eye(8)[:, ::2] + np.eye(8)[:, 1::2]) / sqrt(2)


def close(x, y, tol=1e-12):
    assert np.max(abs(x - y)) < tol


def idle():
    # X+ at AC using the actual 8-home gates, before the measured exposure.
    v = np.eye(8)[:, 2]
    for word in ((2, 3), (2, 2, 3, 3, 3, 2, 2)):
        v = path.walk(word) @ v
        v[4:] = 0
    close(np.outer(v, v.conj()), 0.5 * np.outer(EVEN[:, 1], EVEN[:, 1]))
    return v * sqrt(2)


@cache
def operator():
    fields = path.hardware()[1]
    sector = path.p.law.Sector(
        path.EDGES, {i: 4 * int(i == path.D) for i in path.HOMES}, fields
    )
    pos = [
        next(k for k, w in enumerate(sector.words) if w[sector.owners.index(h)] == 4)
        for h in path.HOMES
    ]
    shift = sector.electric[0]
    terms = []
    for j in (0, 2, 4, 6):
        native = sector._generator([j])[np.ix_(pos, pos)] - shift * np.eye(8)
        x = path.BASIS[:, j // 2]
        close(native, 2 * K * np.outer(x, x))
        terms.append(native)
    all_on = sector._generator([0, 2, 4, 6])[np.ix_(pos, pos)] - shift * np.eye(8)
    close(all_on, sum(terms))
    close(all_on, 2 * K * ODD)
    return all_on


@cache
def branches(j):
    # Ask all six other seats for vacancy, preserving the two possible answers.
    route = () if j == 1 else (path.visit(2 * j, 2) * 2 + path.visit(2 * j + 1, 3) * 2)
    first = np.diag([int(i // 2 == j) for i in range(8)])
    word, yes, no = sky.analysis(2, "X")
    t = path.walk(route + word) @ first
    even = t[yes].conj().T @ t[yes]
    odd = t[no].conj().T @ t[no]
    close(even + odd, first)
    close(odd, np.outer(path.BASIS[:, j], path.BASIS[:, j]))
    return np.eye(8) - first, even, odd


def check():
    reg = path.checks()
    a = operator()
    zero = idle()
    close(a @ zero, 0)
    for k in (0, 1):
        close(a[k, k], K)
        for x in (0, 1):
            # On both outcomes of the initial BD measurement the full
            # conditional odd ray starts at the first logical pole.
            close(abs(path.hardware()[0][0][x, k]) ** 2, 0.5)
            close(abs(path.BASIS[x]) ** 2, np.array([0.5, 0, 0, 0]))
    words = [path.move(*p) for p in path.PAIRS] + [path.phase(i) for i in range(4)]
    for word in words:
        u = path.walk(word)
        close(a @ u, u @ a)
    effects = sum(np.stack(branches(i)) for i in range(4)) / 4
    close(effects[0], 0.75 * np.eye(8))
    close(effects[2] * 8 * K, a)
    for k, axis in enumerate(sky.AXES):
        u = path.walk(path.analyze(axis))
        close(u.conj().T @ a @ u, a)
        m = sum((1 if j < 2 else -1) * branches(j)[2] for j in range(4))
        close(
            u.conj().T @ m @ u,
            path.BASIS @ np.kron(sky.PAULI[k], np.eye(2)) @ path.BASIS.T,
        )
    single = path.walk((1,))
    broken = single.conj().T @ a @ single
    return {
        "manifest": reg["manifest"],
        "extract": reg["extract"],
        "opening_ready_first_pass": reg["probability"],
        "disjoint_price_levels_in_k": [0, 2],
        "one_BA_idle_price_in_k": float(np.vdot(zero, broken @ zero).real / K),
        "one_BA_commutator_norm_in_k": float(
            np.linalg.norm(a @ single - single @ a, ord=2) / K
        ),
    }


def sampling(rng, t, p, sign):
    # The exact conditional measurement for one independent random selector
    # per trial. No detector conditions on an odd event when pricing a trial.
    bd = rng.binomial(t, p, s.WORDS)
    flips = rng.binomial(bd, 0.5)
    yes = rng.binomial(flips, 0.125)
    no = rng.binomial(bd - flips, 0.125)
    odd = yes + no
    plus = rng.binomial(odd, np.clip(0.5 + 0.5 * sign, 0, 1))
    even = rng.binomial(bd - odd, 1 / 7) + rng.binomial(t - bd, 0.25)
    left = t - even - odd
    assert (left >= 0).all()
    sums = {
        "offered": s.WORDS * t,
        "bd": int(bd.sum()),
        "changed": int(flips.sum()),
        "odd_among_changed": int(yes.sum()),
        "odd_among_unchanged_BD": int(no.sum()),
        "odd_plus": int(plus.sum()),
        "odd_minus": int((odd - plus).sum()),
        "even": int(even.sum()),
        "elsewhere": int(left.sum()),
    }
    return sums, flips, odd, plus


def schedule():
    # Replay the original 65,536 lists, including the RNG consumption of
    # the earlier diagnostic draws. The new detections have their own seed.
    rng = np.random.default_rng(s.SEED)
    v = np.zeros((s.WORDS, 4), complex)
    v[:, 0] = 1
    sample = []
    for n in range(1, s.STOPS[-1] + 1):
        flags = rng.integers(2048, size=s.WORDS, dtype=np.uint16)
        sample.append(int(flags[0]))
        s.step(v, flags)
        if n in s.STOPS:
            s.read_means(v, rng)
    return s.angular(v), sample


def run():
    reg = check()
    rng = np.random.default_rng(SEED)
    u, first = schedule()
    logs = []
    reports = []
    for col in u.T:
        sums, _, odd, plus = sampling(rng, s.SHOTS, 0.5, col)
        assert (odd > 0).all()
        logs.append(sums)
        reports.append(2 * plus / odd - 1)
    means = np.array(reports).T
    rad = np.linalg.norm(means, axis=1)
    branch = [sampling(rng, TRIALS, p, u[:, 2]) for p in (0.25, 0.75)]

    def delta(idx):
        return branch[1][idx] - branch[0][idx]

    earlier = 4 * delta(1) / TRIALS
    later = 16 * delta(2) / TRIALS
    positive = 16 * delta(3) / TRIALS
    # The two controls have identical marginal price likelihoods. Read them
    # on separate preparations and preserve the opportunity denominator.
    nulls = []
    for _ in range(2):
        samples = rng.binomial(TRIALS, 0.125, (2, s.WORDS))
        nulls.append(16 * (samples[1] - samples[0]) / TRIALS)
    ledger = []
    for R in s.CUTS:
        f = s.kernel(rad, R)
        ledger.append(
            {
                "R": R,
                "limit": balls.weight(asin(R)),
                "forecast": float((earlier * f).mean()),
                "arrival": float((later * f).mean()),
                "exact_for_words": float(s.kernel(np.linalg.norm(u, axis=1), R).mean()),
                "sign_shift": float(
                    (f - s.kernel(np.linalg.norm(u, axis=1), R)).mean()
                ),
                "late_mark": float((nulls[0] * f).mean()),
                "sharp_AC": float((nulls[1] * f).mean()),
                "se": float(np.std(later * f, ddof=1) / sqrt(s.WORDS)),
                "paired_cost_bound": 20
                * f.max()
                * sqrt(log(10 / 1e-5) / (TRIALS * s.WORDS)),
            }
        )
    all_sums = logs + [b[0] for b in branch]
    count = sum(r["offered"] for r in all_sums)
    n_ac = count - sum(r["bd"] for r in all_sums)
    return {
        "registration": reg,
        "seed": SEED,
        "initial_word": first,
        "axes_p_half": logs,
        "unit_interventions": all_sums[-2:],
        "main_ac_herald_misses": int(rng.negative_binomial(n_ac, 0.5)),
        "main_stock_misses": [
            int(rng.negative_binomial(count, min(1.0, r[-1])))
            for r in path.hardware()[2]
        ],
        "independent_controls_per_p": s.WORDS * TRIALS,
        "angular_average": s.profile(means),
        "early_action_slope": float(earlier.mean()),
        "arriving_action_slope": float(later.mean()),
        "held_north_excess_xyz": (means.T @ (2 * positive - later) / s.WORDS).tolist(),
        "forecast_north_excess_xyz": (u.T @ u[:, 2] / s.WORDS).tolist(),
        "same_early_tag_control": (means.T @ earlier / s.WORDS).tolist(),
        "radii": ledger,
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
