"""A finite entropy ceiling and an independent activation meter on observer 0's mirror."""

import argparse
import json
import math
from collections import defaultdict
from fractions import Fraction as F
from functools import cache
from pathlib import Path

import numpy as np

from ...receivers.stream import digest
from .. import check, decoder, phase, registration
from .. import instrument as ins

HERE = Path(__file__).resolve().parent
SHOTS = phase.SAMPLES
EPS = float(decoder.EPS)
LAMBDA = math.log(3 / 2)
COARSE = math.log(3)
WORK = 3 * math.pi / 2
SEED = 2026121719


def rounded(x):
    return round(float(x), 11)


@cache
def launch(key):
    """Primary triples, optional local duration, no access to unrecorded amplitudes."""
    words = {"V": (0, 0, 0), "P": (4, 0, 0), "R": (0, 0, 4)}
    a = ins.law.primary(words[key[0]], ins.ARM, (0, 0))
    return ins.law.release(a, ins.ARM, int(key[1:]) if len(key) > 1 else 0)


def labels(word):
    return "N" if word[0] else "F" if word[1] else "V"


def primary_reference():
    # Exterior reports name the opening source and whether it still holds the single.
    table = defaultdict(F)
    for origin in "PR":
        for (word, links), p in ins.law.distribution(launch(origin + "0")).items():
            assert not any(links) and word.count(4) == 1
            retained = bool(word[0 if origin == "P" else 2])
            assert abs(4 * p - round(4 * p)) < 1e-13
            table[origin + ("+" if retained else "-"), labels(word)] += F(
                round(4 * p), 8
            )
    trial = sorted({a for a, b in table})
    rows = [[table[a, b] for b in "VNF"] for a in trial]
    assert trial == ["P+", "P-", "R+", "R-"] and all(
        sum(row) == F(1, 4) for row in rows
    )
    assert all(
        (row[1] == F(1, 4)) == (i == "P+") for row, i in zip(rows, trial, strict=True)
    )
    q = [sum(c) for c in zip(*rows, strict=True)]
    best = [max(c) for c in zip(*rows, strict=True)]
    assert q == [F(3, 8), F(1, 4), F(3, 8)] and best == [F(1, 4)] * 3
    return {
        "exterior": trial,
        "columns": "VNF",
        "joint_eighths": [[int(8 * x) for x in row] for row in rows],
        "inverse_guess": [str(s / w) for s, w in zip(q, best, strict=True)],
    }


@cache
def tap(key):
    """Fresh copy, one isolated near-C exposure with a blank centre."""
    # Recheck the actual pair release on each spectator sector. Both labels are neutral.
    prob = 0.0
    work = 0.0
    for (word, links, _), z in launch(key).items():
        assert not any(links)
        s = ins.native(((0, 1),), [word[0], 0])
        live = s.work(s.launch(), s.layers[0])["total"]
        parked = s.work(s.launch(), ())["total"]
        work += abs(z) ** 2 * (live - parked)
        prob += abs(z) ** 2 * sum(p for w, p in s.distribution(1).items() if w[-1] == 4)
    # Spectators or unequal total pair occupations distinguish all sharp alternatives.
    exact = float((phase.fresh(key) @ ins.arm(0))[1])
    assert abs(prob - exact / 2) < 2e-13 and abs(work - WORK * exact) < 2e-13
    return prob


def activation_control():
    sector = ins.native(((0, 1),), [4, 0])
    z = sector.evolve(2)
    assert abs(abs(z[sector.words.index((0, 4))]) ** 2 - 1) < 2e-13
    # Conditional two-contact swap preserves empty vs occupied weight.
    out = []
    for key in ("P0", "R0"):
        q = [0.0, 0.0, 0.0]
        for (word, _), p in ins.law.distribution(launch(key)).items():
            s = ins.native(((0, 1),), word[:2])
            for w, f in s.distribution(2).items():
                q["VNF".index(labels(w))] += p * f
        assert (
            np.max(
                np.abs(np.array(q) - np.array(phase.opening(key[0]), float)[[0, 2, 1]])
            )
            < 1e-12
        )
        out.append(list(map(rounded, q)))
    return out


def verify():
    sites = registration.level202()
    assert sites == check.load("sites")["level202"]
    assert phase.signature() == check.load("primary_freeze")
    training, pred, held = map(
        check.load, ("primary_train", "primary_forecast", "primary_held")
    )
    audit = check.against_counts(training, held, pred)
    truth = phase.followups(True)
    other = phase.probabilities()
    for obs, ref in (
        (training["cal_in"], other[0]),
        (training["cal_out"], other[1]),
        (training["test_in"], phase.followups()),
        (held["test_out"], truth),
    ):
        assert np.max(np.abs(np.asarray(obs) / SHOTS - ref.astype(float))) < EPS
    return sites, training, pred, held, truth, audit


def components(v, side):
    """Reconstruct the one-arm density block from four measured probabilities."""
    n, f, a, b = v
    imag = (n + f) / 2 - a
    real = (n + 3 * f - a) / 2 - 2 * b if not side else f / 2 + a - 2 * b
    return n, f, real, imag


def calibration(train):
    """Read the reference from the four pair-bank rows. No held inputs used."""
    obs = np.asarray(train["cal_out"])[[6, 7, 11, 12]].mean(axis=0) / SHOTS
    out = []
    for side, idx in enumerate(([5, 10, 15, 20], [1, 2, 3, 4])):
        n, f, x, y = components(obs[idx], side)
        v = 1 - n - f
        assert abs(n - 0.25) < EPS and abs(f - 0.375) < EPS and abs(v - 0.375) < 2 * EPS
        assert abs(x) < 4.5 * EPS and abs(y) < 2 * EPS
        # Outer interval for both sharp log contrasts. Primary theory removes coherence.
        lo = math.log(min(f - EPS, v - 2 * EPS) / (n + EPS))
        hi = math.log(max(f + EPS, v + 2 * EPS) / (n - EPS))
        assert lo < LAMBDA < hi
        out.append(
            {
                "V_N_F_real_imag": list(map(rounded, [v, n, f, x, y])),
                "sharp_gain_interval": [rounded(lo - 1e-10), rounded(hi + 1e-10)],
            }
        )
    return out


def negplogp(x):
    return -x * math.log(x) if x > 0 else 0.0


def error_interval(x, e):
    lo = max(0.0, x - e)
    hi = min(1.0, x + e)
    assert hi >= lo
    return min(negplogp(lo), negplogp(hi)), negplogp(np.clip(1 / math.e, lo, hi))


def interval_sum(terms):
    return np.sum([error_interval(x, e) for x, e in terms], axis=0)


def entropy_bounds(v, e, side):
    n, f, x, y = components(v, side)
    a, b, c, d = e
    ex = (a + 3 * b + c) / 2 + 2 * d if not side else b / 2 + c + 2 * d
    ey = (a + b) / 2 + c
    # Lipschitz bound for the length of the occupied two-level polarization.
    radius = math.hypot(n - f, 2 * x, 2 * y)
    error = (a + b + math.hypot(a + b, 2 * ex, 2 * ey)) / 2
    blank = 1 - n - f, a + b
    eig = [blank, ((n + f - radius) / 2, error), ((n + f + radius) / 2, error)]
    diag = [blank, (n, a), (f, b)]
    return interval_sum(eig), interval_sum(diag)


def det_bounds(values, tolerance):
    ent = np.zeros(2)
    diag = np.zeros(2)
    occ = np.zeros(2)
    for side, idx in enumerate(([5, 10, 15, 20], [1, 2, 3, 4])):
        v = values[idx]
        e = tolerance[idx]
        s, h = entropy_bounds(v, e, side)
        ent += s
        diag += h
        occ += np.array([v[0] - e[0], v[0] + e[0]])
    return ent, diag, occ


def sampled(held, pred, truth):
    rng = np.random.default_rng(SEED)
    report = []
    for i, keys in enumerate(phase.HELD):
        exact = truth[i].astype(float)
        tests = np.asarray(held["test_out"][i]) / SHOTS
        estimates = np.asarray(pred["predictions"][i], float) / pred["prediction_unit"]
        limit = np.asarray(pred["allowance_billionths"][i]) / 1e9 + EPS
        s0, d0, n0 = det_bounds(exact, np.full_like(exact, 2e-13))
        arm, diag, occ = det_bounds(tests, np.full_like(tests, EPS))
        mirror, _, n = det_bounds(estimates, limit)
        assert mirror[0] <= s0[0] <= s0[1] <= mirror[1]
        assert arm[0] <= s0[0] <= s0[1] <= arm[1]
        assert diag[0] <= d0[0] <= d0[1] <= diag[1]
        rates = np.array([tap(k) for k in keys])
        hits = rng.binomial(SHOTS, rates)
        assert np.max(np.abs(rates - hits / SHOTS)) < EPS
        active = 2 * hits.sum() / SHOTS + np.array([-4 * EPS, 4 * EPS])
        for lo, hi in (active, n, occ):
            assert lo <= n0[0] <= n0[1] <= hi
        ds = LAMBDA * (active - 0.5)
        ds_m = LAMBDA * (n - 0.5)
        defect = 2 * math.log(4) - LAMBDA * (2 - active) - arm[::-1]
        assert defect[0] > 0

        def bounds(x):
            # Outward to 1e-8. Numerical rounding cushion 1e-10.
            return [
                math.floor((x[0] - 1e-10) * 1e8) / 1e8,
                math.ceil((x[1] + 1e-10) * 1e8) / 1e8,
            ]

        report.append(
            {
                "arms": keys,
                "C_tap_hits": hits.tolist(),
                "S_from_mirror": bounds(mirror),
                "S_from_local": bounds(arm),
                "S_sharp": bounds(diag),
                "dS_from_mirror": bounds(ds_m),
                "dS_from_activation": bounds(ds),
                "relative_entropy": bounds(defect),
            }
        )
    return report


def same_energy(train):
    # Arms have fair P/R marginals throughout. Correlate only the openings.
    exact = phase.probabilities()[0]
    obs = np.array(train["cal_in"]) / SHOTS

    def contrast(a):
        return a[6] - a[7] - a[11] + a[12]

    gap = contrast(exact)
    data = contrast(obs)
    assert list(gap[:3]) == [0, F(-1, 256), F(69, 4096)]
    assert max(abs(gap.astype(float) - data)) < 4 * EPS
    return {
        "coefficient_at_returns_1_2_3": [str(z) for z in gap[:3]],
        "sampled": [rounded(z) for z in data[:3]],
        "radius": 4 * EPS,
    }


def hidden(pred, held):
    """R2 and the equal primary reference agree in V,N,F and in launch work."""
    i = phase.HELD.index(("R2", "R1"))
    axis = [5, 10, 15, 20]
    row = (phase.fresh("R2") @ ins.arm(0))[1:]
    n, f, x, y = components(row, 0)
    assert (n, f, x, y) == (F(1, 4), F(3, 8), F(-1, 8), F(-1, 8))
    v = np.asarray(held["test_out"][i])[axis] / SHOTS
    w = np.asarray(pred["predictions"][i], float)[axis] / pred["prediction_unit"]
    err = np.asarray(pred["allowance_billionths"][i])[axis] / 1e9 + EPS
    arm, diag = entropy_bounds(v, np.full(4, EPS), 0)
    mirror, _ = entropy_bounds(w, err, 0)
    assert w[2] - err[2] > 0.43 and diag[0] - mirror[1] > 0.08
    assert abs(tap("R2") - (tap("P0") + tap("R0")) / 2) < 2e-13
    s = math.sqrt(3)
    return {
        "case": phase.HELD[i],
        "side": "left",
        "sharp_VNF": ["3/8", "1/4", "3/8"],
        "reference_tap": "5/16",
        "R2_tap": "7/16",
        "tap_from_arm": rounded(v[2]),
        "tap_from_mirror": rounded(w[2]),
        "mirror_radius": rounded(err[2] + 1e-10),
        "exact_entropy_loss": rounded(3 * math.log(4 / 3) / 8),
        "local_gap_lower": rounded(diag[0] - arm[1] - 1e-10),
        "mirror_gap_lower": rounded(diag[0] - mirror[1] - 1e-10),
        "middle_slope_toward_reference": rounded(math.log((5 + s) / (5 - s)) / (4 * s)),
    }


def result():
    sites, train, pred, held, truth, audit = verify()
    rows = sampled(held, pred, truth)
    risk = 40000 * math.exp(-2 * SHOTS * EPS**2)
    assert risk < 0.001

    def certain(row, key):
        a, b = row[key]
        return int(a > 0) - int(b < 0)

    def gap(row, key):
        return row["S_sharp"][0] - row[key][1]

    stats = {
        "panels": len(rows),
        "central_dS_signs": sum(certain(row, "dS_from_mirror") != 0 for row in rows),
        "activation_dS_signs": sum(
            certain(row, "dS_from_activation") != 0 for row in rows
        ),
        "opposite_signs": sum(
            certain(row, "dS_from_mirror") * certain(row, "dS_from_activation") == -1
            for row in rows
        ),
        "resolved_sharp_gaps_local": sum(gap(row, "S_from_local") > 0 for row in rows),
        "resolved_sharp_gaps_mirror": sum(
            gap(row, "S_from_mirror") > 0 for row in rows
        ),
        "largest_resolved_gap": rounded(max(gap(row, "S_from_mirror") for row in rows)),
        "min_KL_lower": min(row["relative_entropy"][0] for row in rows),
    }
    return {
        "sites": sites,
        "inputs": phase.signature()
        | {"primary_held.json": digest(phase.HERE / "primary_held.json")},
        "scope": "isolated neutral cut, independent equal P/R openings, local entropy of the two arms",
        "primary_held_passes": audit["arm_single_and_joint"] + audit["late"],
        "reference": primary_reference(),
        "after_two_contact_swap": activation_control(),
        "source_work_per_N": rounded(WORK),
        "coefficient_fine_per_work": rounded(LAMBDA / WORK),
        "coefficient_near_per_work": rounded(COARSE / WORK),
        "same_work": same_energy(train),
        "coherent_control": hidden(pred, held),
        "C_tap_seed": SEED,
        "shots": SHOTS,
        "eps": EPS,
        "family_risk_upper": math.ceil(risk * 1e9) / 1e9,
        "observed_reference": calibration(train),
        "summary": stats,
        "comparisons": rows,
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    path = HERE / "receipt.json"
    raw = json.dumps(result(), indent=2, allow_nan=False) + "\n"
    if p.parse_args().write:
        path.write_text(raw)
    else:
        assert path.read_text() == raw
    print(json.loads(raw)["summary"])
