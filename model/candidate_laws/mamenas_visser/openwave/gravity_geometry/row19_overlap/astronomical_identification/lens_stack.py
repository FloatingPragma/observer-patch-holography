"""Use the published mass moment and radial weights for the 50–300 kpc lensing stacks."""

import argparse
import hashlib
import json
import math
from pathlib import Path
from urllib.request import urlopen

from galaxies import G_KPC
from review import HERE, receipt

TABLE1 = "https://content.cld.iop.org/journals/2041-8205/969/1/L3/revision1/apjlad54b0t1_mrt.txt"
FINGERPRINT = "2d2f446b70fbc74d8fa6fe66b51f69ac7615dcec1214a4f75bb62f900c947c71"
# Mistele et al. Table 2 prints the exact effective-mass *estimator* of (A2)
# to two decimal places. Carry the half-last-place error into the bounds.
TABLE2 = {
    "All": [
        (10.10, 137.3, 11.5),
        (10.66, 182.1, 10.8),
        (10.96, 204.7, 8.2),
        (11.29, 260.2, 6.2),
    ],
    "LTG": [
        (10.08, 137.4, 11.9),
        (10.66, 180.1, 13.6),
        (10.95, 200.5, 11.9),
        (11.23, 236.1, 15.9),
    ],
}


def extract(raw):
    assert hashlib.sha256(raw).hexdigest() == FINGERPRINT
    result = {}
    for name in TABLE2:
        rows = []
        for line in raw.decode("ascii").splitlines():
            if line[:24].strip() != name:
                continue
            radius = float(line[25:32])
            if 50 < radius < 300:
                cols = list(map(float, line[33:].split()))
                rows.append([radius, cols[::3], cols[1::3], cols[2::3]])
        assert len(rows) == 6 and all(len(s[1]) == 4 for s in rows)
        result[name] = rows
    return dict(publisher=TABLE1, sha256=FINGERPRINT, rows=result)


def extremum(factors, weights, lower, upper, target, maximize):
    """Exact bounded linear optimization given the weighted mean of x_R."""
    # weights sum to one. Allocate the known excess over the lower bound
    # to radii with the cheapest/dearest positive coefficient first.
    residual = target - lower
    total = lower * sum(w * f for w, f in zip(weights, factors))
    for j in sorted(range(len(weights)), key=factors.__getitem__, reverse=maximize):
        used = min(residual, weights[j] * (upper - lower))
        total += factors[j] * used
        residual -= used
    assert abs(residual) < 1e-12
    return total


def run():
    raw = json.loads((HERE / "lens-weights.json").read_bytes())
    assert raw["sha256"] == FINGERPRINT
    sky = json.loads((HERE / "astronomy.json").read_bytes())
    result = {}
    for population, samples in raw["rows"].items():
        rows = []
        for j, (logmass, meas, err) in enumerate(TABLE2[population]):
            radii = [x[0] for x in samples]
            weights = [x[2][j] ** -2 for x in samples]
            weights = [w / sum(weights) for w in weights]
            check = sum(x[1][j] * w for x, w in zip(samples, weights))
            assert abs(meas - check) < 0.1, (population, meas, check)
            # Each normalized weight can move by at most the extreme ratio of
            # unnormalized ratios due to the last printed statistical-error digit.
            smallest_sigma = min(x[2][j] for x in samples)
            tv = 0.5 * (((smallest_sigma + 0.005) / (smallest_sigma - 0.005)) ** 2 - 1)
            syst_values = [x[3][j] for x in samples]
            systematic = (
                sum(x * w for x, w in zip(syst_values, weights))
                + 0.005
                + tv * (max(syst_values) - min(syst_values))
            )
            obs = [
                meas - 2 * err - systematic - 0.15,
                meas + 2 * err + systematic + 0.15,
            ]
            edge = sky["quadrature"]["optical"][j]["log10_mass_bin"]
            lo, hi = (10 ** (m - 9) for m in edge)
            out = {}
            for tag in ("additive", "quadrature"):
                coefficient = sky[tag]["normalization_from_development"]
                bounds = []
                for mass, maximizing, s in ((lo, False, -1), (hi, True, 1)):
                    factors = [
                        math.sqrt(
                            (
                                coefficient
                                if tag == "quadrature"
                                else coefficient * math.sqrt(mass)
                            )
                            + 1e9 * G_KPC * math.sqrt(mass) / (r - s * 0.005)
                        )
                        for r in radii
                    ]
                    bounds.append(
                        extremum(
                            factors,
                            weights,
                            lo**0.25,
                            hi**0.25,
                            10 ** ((logmass + s * 0.005 - 9) / 4)
                            + s * tv * (hi**0.25 - lo**0.25),
                            maximizing,
                        )
                        + s * tv * (max(factors) * hi**0.25 - min(factors) * lo**0.25)
                    )
                out[tag] = dict(
                    kms=bounds,
                    inside_measurement_band=bounds[0] <= obs[1] and bounds[1] >= obs[0],
                )
            rows.append(
                dict(
                    effective_logmass=logmass,
                    observed=meas,
                    quoted_error=err,
                    radius_weighted_table1_kms=check,
                    systematic_bound=systematic,
                    radial_weight_tv_bound=tv,
                    observation_band=obs,
                    linear_bounds=out,
                )
            )
        result[population] = rows
    return result


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    group = cli.add_mutually_exclusive_group()
    group.add_argument(
        "--table1",
        type=Path,
        help="Recheck against a local copy of the publisher's full table",
    )
    group.add_argument(
        "--publisher",
        action="store_true",
        help="Verify the publisher's machine-readable table via HTTPS",
    )
    args = cli.parse_args()
    if args.publisher or args.table1:
        raw = (
            urlopen(TABLE1, timeout=30).read()
            if args.publisher
            else args.table1.read_bytes()
        )
        receipt("lens-weights.json", extract(raw), args.write)
    result = run()
    receipt("matched-lensing.json", result, args.write)
    for population, rows in result.items():
        print(
            population,
            [
                (
                    r["observed"],
                    {
                        t: (
                            list(map(lambda x: round(x, 2), v["kms"])),
                            v["inside_measurement_band"],
                        )
                        for t, v in r["linear_bounds"].items()
                    },
                )
                for r in rows
            ],
        )
