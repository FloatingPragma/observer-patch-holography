"""Infer charge, entropy, clock area and volume from four independent observer registers."""

import argparse
import gzip
import hashlib
import json
from fractions import Fraction
from math import atanh, log, sqrt
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
STATION = HERE.parents[1] / "row26_stationarity"
sys.path.insert(0, str(STATION / "ordinary_equilibrium"))
from certificate import Jet, covariance, shape  # noqa: E402
from check import ACTIVE, FAMILY_LOG, decode, estimate, priced_point  # noqa: E402

OUT = HERE / "results.json"


def mean_error(n, width=1):
    return width * sqrt(FAMILY_LOG / (2 * n))


def tick_radius(n):
    # All four actual ordinary polarized active probabilities exceed 1/4.
    # Truncation at 320 and the worst geometric second moment 28 cover the
    # full enrolled counts, including failed comparisons and zero ticks.
    return sqrt(56 * FAMILY_LOG / n) + 640 * FAMILY_LOG / (3 * n) + 4 * (3 / 4) ** 320


def certified_volume_setting(cell, a, b):
    """Enclose the exact balancing probability from the two source covariances."""
    rho = Fraction(2, 71)
    sums = covariance(rho, cell["edges"], cell["matched"])
    assert sums[0][1] == sums[1][0] == 0
    alpha, beta = Fraction(a), Fraction(b)
    var_d, var_c = sums[0][0] / 36, sums[1][1] / 576
    polarization = Fraction(1, 3)
    overlaps = [(1 + 2 * polarization**2) / 3, (1 - polarization**2) / 3]
    self_minus = (1 - overlaps[0]) / 2
    opposite = 1 / (1 - self_minus**2)
    gains = [(opposite / (1 - x) - opposite) / 2 for x in overlaps]
    u0 = opposite + gains[0] * (1 + rho)
    v0 = opposite + gains[1]
    u = u0 + gains[0] * alpha * var_d
    dv = gains[1] * var_c
    reference = shape(Jet(u0), Jet(v0))[1].v
    tolerance = Fraction(1, 10**11)

    def residual(y):
        return shape(Jet(u), Jet(v0 + dv * y, dv))[1]

    lo, hi = residual(beta - tolerance), residual(beta + tolerance)
    assert lo.v.hi < reference.lo and hi.v.lo > reference.hi
    slope = residual(estimate(b, 1.1e-11)).d
    assert slope.lo > 0
    actual = residual(beta).v - reference
    return max(abs(float(actual.lo)), abs(float(actual.hi))) + 1e-24


def analyze(raw):
    with (STATION / "conditioned_equilibrium" / "certificate.json").open() as src:
        cert = json.load(src)
    assert (
        hashlib.sha256((HERE / "DESIGN.md").read_bytes()).hexdigest() == raw["design"]
    )
    eta_bounds = [int(v) / 2 ** cert["bits"] for v in cert["price_dyadic"]]
    eta = sum(eta_bounds) / 2
    eta_band = estimate(eta, 2e-14)
    mu = int(cert["volume_multiplier_dyadic"][0]) / 2 ** cert["bits"]
    mu_band = estimate(mu, 2e-14)
    n = raw["starts_per_clock_orbit"]
    starts = raw["starts_per_word_panel"]
    r_tick = tick_radius(n)
    cell = json.loads((STATION / "conditioned_equilibrium" / "cell.json").read_text())
    match = [e for e, b in zip(cell["edges"], cell["matched"], strict=True) if b]
    pair_averages = [
        sum(1 - 2 * (((w >> i) ^ (w >> k)) & 1) for i, k in match) / 6
        for w in range(4096)
    ]
    ordinary_words = raw["panels"][0]["ordinary"]
    calibration_n = sum(ordinary_words)
    rho = (
        sum(c * x for c, x in zip(ordinary_words, pair_averages, strict=True))
        / calibration_n
    )
    rho_radius = mean_error(calibration_n, 2)
    assert abs(rho - 2 / 71) < rho_radius
    j = atanh(rho)
    j_radius = max(j - atanh(rho - rho_radius), atanh(rho + rho_radius) - j)
    rx = mean_error(n)
    assert n * 2 * 13 * (0.75**320) < 0.0001
    readings = []
    for rec in raw["panels"]:
        first, ordinary, counts = rec["before"], rec["ordinary"], rec["retained"]
        assert (
            len(counts) == 4096
            and sum(first) == starts
            and all(
                0 < c <= o <= t for c, o, t in zip(counts, ordinary, first, strict=True)
            )
        )
        m = sum(counts)
        assert abs(sum(ordinary) / starts - raw["ordinary_gate_fraction"]) < mean_error(
            starts
        )
        fair = rec["source"] == "fair_sign"
        accept = (0.5 - 0.5 * (rec["a"] * (1 + 2 / 71) + rec["b"])) if fair else 0.5
        assert abs(m / sum(ordinary) - accept) < mean_error(sum(ordinary))
        commissioning = rec["commissioning"]
        assert abs(
            commissioning["clear_six"] / commissioning["starts"]
            - raw["ordinary_gate_fraction"]
        ) < mean_error(commissioning["starts"])
        assert sum(commissioning["intervention_signs"]) == commissioning["clear_six"]
        assert abs(
            commissioning["clear_both"] / commissioning["clear_six"] - accept
        ) < mean_error(commissioning["clear_six"])
        singles = [
            sum(c for w, c in enumerate(counts) if (w >> v) & 1) / m for v in range(12)
        ]
        assert max(abs(p - 0.5) for p in singles) < mean_error(m)
        entropy = -sum(c / m * log(c / m) for c in counts)
        # Uniform support band is tested against every measured word, with
        # the same Bonferroni budget. On that band surprisal has range log 4.
        # The plugin divergence has E[D] <= 4095/m (log x <= x-1); Markov
        # spends an additional 0.0025 across the 13 independently thinned banks.
        assert (
            min(counts) / m - mean_error(m) > 1 / 8192
            and max(counts) / m + mean_error(m) < 1 / 2048
        )
        e_entropy = mean_error(m, log(4)) + 4095 * 13 / (0.0025 * m)
        energy_tags = (
            -6 * j * sum(c * z for c, z in zip(counts, pair_averages, strict=True)) / m
        )
        energy_pair = -6 * j * (12 * rec["ab_plus"] / n - 7)
        e_pair = 72 * (j + j_radius) * rx + abs(energy_pair / j) * j_radius
        e_tags = 12 * (j + j_radius) * mean_error(m) + abs(energy_tags / j) * j_radius
        assert abs(energy_tags - energy_pair) < e_pair + e_tags
        ranges = []
        for strata in rec["clock_orbits"]:
            for s in strata:
                decode(s, ACTIVE)
            assert sum(s[0] for s in strata) == n
            ranges.append(sum(s[1] for s in strata) / n)
        u, v = ranges
        ab, vb = shape(Jet(estimate(u, r_tick)), Jet(estimate(v, r_tick)))
        area, volume = shape(Jet(u), Jet(v))
        av = (float(area.v.lo), float(volume.v.lo))
        priced, priced_err = priced_point(u, v, [r_tick, r_tick], eta_band, mu_band)
        r_geom = [
            max(abs(float(z.lo) - y), abs(float(z.hi) - y)) + 2e-13
            for z, y in zip((ab.v, vb.v), av, strict=True)
        ]
        readings.append(
            {
                "source": rec["source"],
                "a": rec["a"],
                "b": rec["b"],
                "pass_fraction": m / starts,
                "largest_single_site_offset": max(abs(p - 0.5) for p in singles),
                "single_site_error": mean_error(m),
                "entropy": entropy,
                "tags": energy_tags,
                "pairs": energy_pair,
                "area": av[0],
                "volume": av[1],
                "priced_geometry": priced,
                "err": {
                    "entropy": e_entropy,
                    "tags": e_tags,
                    "pairs": e_pair,
                    "area": r_geom[0],
                    "volume": r_geom[1],
                    "priced_geometry": priced_err,
                },
            }
        )
    base = readings[0]
    summary = []
    for rd in readings[1:]:
        out = {
            k: rd[k]
            for k in (
                "source",
                "a",
                "b",
                "pass_fraction",
                "largest_single_site_offset",
                "single_site_error",
            )
        }
        for k in ("entropy", "tags", "pairs", "area", "volume"):
            d = rd[k] - base[k]
            err = rd["err"][k] + base["err"][k]
            out[k] = {"change": d, "interval": [d - err, d + err]}
        out["relative_entropy_nats"] = out["tags"]["change"] - out["entropy"]["change"]
        ds = out["entropy"]["change"]
        da = out["area"]["change"]
        residual = ds + eta * da
        e = (
            rd["err"]["entropy"]
            + base["err"]["entropy"]
            + eta * (rd["err"]["area"] + base["err"]["area"])
            + 1e-13
        )
        out["entropy_plus_priced_area"] = {
            "change": residual,
            "interval": [residual - e, residual + e],
        }
        if rd["source"] == "fixed_volume":
            volume_floor = certified_volume_setting(cell, rd["a"], rd["b"])
            out["roundoff_bound_on_volume_contrast"] = volume_floor
            assert out["volume"]["interval"][0] <= 0 <= out["volume"]["interval"][1]
            # At the exact common volume we can use the measured Lagrangian
            # on the *same* two clock means to propagate correlated errors.
            value = ds + rd["priced_geometry"] - base["priced_geometry"]
            error = abs(mu) * volume_floor + (
                rd["err"]["entropy"]
                + base["err"]["entropy"]
                + rd["err"]["priced_geometry"]
                + base["err"]["priced_geometry"]
            )
            out["common_volume_entropy_plus_priced_area"] = {
                "change": value,
                "interval": [value - error, value + error],
            }
            assert value + error < 0
            lo, hi = (0, 1) if rd["a"] < 0 else (1, 0)
            for k in ("tags", "pairs", "entropy"):
                assert (
                    out[k]["interval"][lo] > 0
                    if rd["a"] < 0
                    else out[k]["interval"][lo] < 0
                )
            assert (
                out["area"]["interval"][hi] < 0
                if rd["a"] < 0
                else out["area"]["interval"][hi] > 0
            )
        if rd["source"] == "free_volume":
            x, y = out["volume"]["interval"]
            assert x * y > 0
        if rd["source"] == "fair_sign":
            assert all(
                out[k]["interval"][0] <= 0 <= out[k]["interval"][1]
                for k in ("entropy", "tags", "pairs", "area", "volume")
            )
        summary.append(out)
    return {
        "price": eta,
        "pair_coefficient_from_ordinary_words": [j - j_radius, j + j_radius],
        "price_source": "Certified ordinary t=1/3, k=1 reference",
        "simultaneous_coverage_at_least": 0.99,
        "ordinary": base,
        "contrasts": summary,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    with gzip.open(HERE / "records.json.gz", "rt") as f:
        obj = analyze(json.load(f))
    text = json.dumps(obj, sort_keys=True, indent=2, allow_nan=False) + "\n"
    if args.write:
        OUT.write_text(text)
    if OUT.read_text() != text:
        raise ValueError(
            "Independent charge and geometry replay differs from saved inference"
        )
    arm = obj["contrasts"][0]
    print(
        "Fixed-volume source",
        arm["a"],
        "pair charge",
        arm["pairs"],
        "area",
        arm["area"],
    )


if __name__ == "__main__":
    main()
