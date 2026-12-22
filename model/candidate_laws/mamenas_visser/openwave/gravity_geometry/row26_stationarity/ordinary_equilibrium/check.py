"""Replay the two independent region measurements and their simultaneous confidence bounds."""

import argparse
import gzip
import hashlib
import json
from fractions import Fraction
from math import atanh, log, sqrt
from pathlib import Path

from certificate import Interval, Jet, atanh_interval, certificate, shape

HERE = Path(__file__).resolve().parent
ACTIVE = (1, 3, 5)
FAMILY_LOG = log(2 * 100000 / 0.005)
PREP = {
    "ordinary": Fraction(8, 27),
    "opposite_source": Fraction(4, 9),
    "anticopy": Fraction(-8, 27),
    "independent": Fraction(),
}
OUT = HERE / "results.json"


def tick_error(n):
    # One stopped return has second moment below 20. The chance that any
    # enrolled return exceeds 256 opportunities is accounted for separately.
    p = 8 / 27
    return (
        sqrt(40 * FAMILY_LOG / n) + 2 * 256 * FAMILY_LOG / (3 * n) + (1 - p) ** 256 / p
    )


def estimate(value, error):
    return Interval(
        Fraction.from_float(value - error), Fraction.from_float(value + error)
    )


def bound(z):
    return float(max(abs(z.lo), abs(z.hi)))


def calibration(rho, u, d, k):
    au, vu = shape(Jet(u, 1), Jet(d))
    ad, vd = shape(Jet(u), Jet(d, 1))
    j = Interval(atanh_interval(rho.lo).lo, atanh_interval(rho.hi).hi)
    eta = 6 * j / (k * (au.d - ad.d * vu.d / vd.d))
    return eta, eta * ad.d / vd.d, j


def decode(row, active):
    n, ticks, signs = row
    if (
        n <= 0
        or len(signs) != 8
        or sum(signs[i] for i in active) != n
        or not 0 <= ticks <= sum(signs)
    ):
        raise ValueError("Incomplete booked clock cycles")
    return ticks / n


def info(rec, match, nwords, trials, values):
    words = rec["words"]
    if len(words) != 4096 or min(words) <= 0 or sum(words) != nwords:
        raise ValueError("Incomplete twelve-reader register")
    active = (0, 2, 4) if rec["changed"] else ACTIVE
    if len(rec["clock_edges"]) != len(match):
        raise ValueError("Missing seam clock")
    ticks = []
    for strata in rec["clock_edges"]:
        for cls in strata:
            decode(cls, active)
        if sum(z[0] for z in strata) != trials:
            raise ValueError("Missing enrolled pair")
        ticks.append(sum(z[1] for z in strata))
    means = [
        sum(t for t, m in zip(ticks, match, strict=True) if m == target)
        / (trials * match.count(target))
        for target in (True, False)
    ]
    entropy = -sum(c / nwords * log(c / nwords) for c in words)
    score = sum(c * v for c, v in zip(words, values, strict=True)) / nwords
    return (entropy, score, *means)


def orbit_point(u, d):
    a, v = shape(Jet(u), Jet(d))
    return float(a.v.lo), float(v.v.lo)


def priced_point(u, d, errors, eta, mu):
    # Mean-value bound on this *single* priced observable preserves cancellation
    # of the area and volume errors in the direction of the crossing seams.
    au, vu = shape(Jet(estimate(u, errors[0]), 1), Jet(estimate(d, errors[1])))
    ad, vd = shape(Jet(estimate(u, errors[0])), Jet(estimate(d, errors[1]), 1))
    a0, v0 = shape(Jet(u), Jet(d))
    value = eta * a0.v - mu * v0.v
    err = (
        bound(eta * au.d - mu * vu.d) * errors[0]
        + bound(eta * ad.d - mu * vd.d) * errors[1]
    )
    return float((value.lo + value.hi) / 2), err + float(value.hi - value.lo) + 2e-12


def reread(rec):
    trials = rec["trials_per_edge"]
    nw = rec["trials_per_word_bank"]
    e_word = (log(nw) + 1) * sqrt(FAMILY_LOG / (2 * nw)) + 4095 / nw
    e_flag = sqrt(FAMILY_LOG / (2 * trials))
    e_score = 12 * sqrt(FAMILY_LOG / (2 * nw))
    edges, match = rec["edgelist"], rec["matching"]
    dimers = [e for e, yes in zip(edges, match, strict=True) if yes]
    assert sorted(v for e in dimers for v in e) == list(range(12))
    values = [
        sum(1 - 2 * (((w >> i) ^ (w >> j)) & 1) for i, j in dimers) for w in range(4096)
    ]
    err = [tick_error(trials * m) for m in (6, 24)]
    regimes = [decode(z, ACTIVE) for z in rec["ordinary_clocks"]]
    gain = (regimes[1] - regimes[0]) / 2
    gain_band = estimate(gain, tick_error(trials))
    if not gain_band.lo < Fraction(9, 32) < gain_band.hi:
        raise ValueError(
            "Ordinary clock contrast disagrees with the two-reader instrument"
        )
    assert (
        rec["source_design"]
        == hashlib.sha256((HERE / "DESIGN.md").read_bytes()).hexdigest()
    )
    individual = rec["individual"]
    assert (
        individual["starts"] == individual["pre_and_post_agree"]
        and individual["branch_readings"] == 60 * individual["starts"]
    )
    assert (
        sum(individual["service_signs"][i] for i in ACTIVE) == 30 * individual["starts"]
    )
    assert sum(individual["service_signs"]) == sum(individual["opportunities"])
    # Every started cycle has p >= 8/27 (also for the changed comparator).
    ncycles = trials * (30 * sum(map(len, rec["panels"].values())) + 2)
    tail = ncycles * (1 - 8 / 27) ** 256
    assert tail < 0.005 and rec["squared_length_rank"]["ranks"] == [30, 30]
    results = {
        "design": rec["source_design"],
        "panels": sum(map(len, rec["panels"].values())),
        "individual_sweeps": individual["starts"],
        "simultaneous_coverage_at_least": 0.99,
        "tail_probability_bound": tail,
        "one_entropy_error_nats": e_word,
        "orbit_clock_errors": err,
        "measured_clock_gain": gain,
        "clock_gain_interval": gain_band.display(),
        "preparations": {},
    }
    for label, rat in PREP.items():
        rows = rec["panels"][label]
        indexed = {
            (r["path"], r["strain"], r["changed"]): info(r, match, nw, trials, values)
            for r in rows
        }
        s0, m0, u0, v0 = indexed["ordinary", 0, False]
        assert abs(m0 - 6 * float(rat)) < e_score
        assert (
            abs(u0 - (45 / 32 + 9 / 32 * float(rat))) < err[0]
            and abs(v0 - 45 / 32) < err[1]
        )
        if not rat:
            results["preparations"][label] = {
                "ordinary_area_gradient_at_fixed_volume": 0,
                "ordinary_entropy_gradient": 0,
                "measured_dimer_sum": m0,
            }
            continue
        source = rec["calibration"][label]
        sign = -1 if label == "anticopy" else 1
        assert sum(source) == trials
        rho = sign * sum(source[i] for i in ACTIVE) / sum(source)
        rho_band = estimate(rho, e_flag)
        assert rho_band.lo < rat < rho_band.hi
        measured, _, j_band = calibration(
            rho_band, estimate(u0, err[0]), estimate(v0, err[1]), gain_band
        )
        exact = certificate(rat, edges, match)
        assert measured.lo <= exact["eta"][0] <= exact["eta"][1] <= measured.hi
        j = atanh(rho)
        jerr = max(abs(j - float(j_band.lo)), abs(j - float(j_band.hi)))
        gamma = 6 * j / gain
        gamma_band = 6 * j_band / gain_band
        gamma_err = max(
            abs(gamma - float(gamma_band.lo)), abs(gamma - float(gamma_band.hi))
        )
        contrasts = []
        for (name, t, changed), pos in indexed.items():
            if t <= 0:
                continue
            neg = indexed[name, -t, changed]
            delta_m, delta_u = pos[1] - neg[1], pos[2] - neg[2]
            residual = -j * delta_m + gamma * delta_u
            uncertainty = (
                2 * bound(j_band) * e_score
                + jerr * abs(delta_m)
                + 2 * bound(gamma_band) * err[0]
                + gamma_err * abs(delta_u)
            )
            if (abs(residual) > uncertainty) != changed:
                raise ValueError(
                    f"Independent word/clock prediction on {label}/{name}/{t}/{changed}: {residual} ± {uncertainty}"
                )
            contrasts.append(
                {
                    "path": name,
                    "half_width": t,
                    "changed_comparator": changed,
                    "entropy_slope": (pos[0] - neg[0]) / (2 * t),
                    "word_modular_slope": -j * delta_m / (2 * t),
                    "clock_modular_slope": -gamma * delta_u / (2 * t),
                    "word_minus_clock_nats": residual,
                    "contrast_error_nats": uncertainty,
                }
            )
        eq_price = Interval(*map(Fraction.from_float, exact["eta"]))
        eq_vol = Interval(*map(Fraction.from_float, exact["volume_coefficient"]))
        b0, be0 = priced_point(u0, v0, err, eq_price, eq_vol)
        a0, vol0 = orbit_point(u0, v0)
        witness = []
        for (name, strain, changed), (s, _, u, v) in indexed.items():
            if name not in ("ceiling_split", "parity") or changed:
                continue
            b, be = priced_point(u, v, err, eq_price, eq_vol)
            a, vol = orbit_point(u, v)
            value = s - s0 + b - b0
            unc = be0 + be + 2 * e_word
            witness.append(
                {
                    "path": name,
                    "strain": strain,
                    "delta_S": s - s0,
                    "delta_A_tick2": a - a0,
                    "delta_V_tick3": vol - vol0,
                    "fixed_volume_generalized_entropy_change": value,
                    "interval": [value - unc, value + unc],
                }
            )
            if label == "ordinary" and abs(strain) == 1 / 64:
                assert value > unc if name == "ceiling_split" else value < -unc
        results["preparations"][label] = {
            "rho_measured": rho,
            "eta_from_independent_calibration": measured.display(),
            "exact": exact,
            "signed_held_pairs": contrasts,
            "fixed_volume": witness,
        }
    return results


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    with gzip.open(HERE / "records.json.gz", "rt") as input_file:
        raw = json.load(input_file)
    result = reread(raw)
    data = json.dumps(result, sort_keys=True, indent=2, allow_nan=False) + "\n"
    if args.write:
        OUT.write_text(data)
    if data != OUT.read_text():
        raise ValueError("Results differ from the archived replay")
    row = result["preparations"]["ordinary"]
    print(
        f"{result['panels']} banks, ordinary area price {row['eta_from_independent_calibration']}, "
        f"fixed-volume second derivative {row['exact']['generalized_entropy_second']}"
    )


if __name__ == "__main__":
    main()
