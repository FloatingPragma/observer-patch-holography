"""Test the one-partner mass budget against independent weak-lensing velocities."""

import argparse
from hashlib import sha256
import json
import math
from pathlib import Path
from statistics import NormalDist

HERE = Path(__file__).resolve().parent
TABLE_SHA256 = "2d2f446b70fbc74d8fa6fe66b51f69ac7615dcec1214a4f75bb62f900c947c71"
LOG_MASS_UPPER = (10.5, 10.8, 11.1, 11.5)
G = 4.30091727e-9  # Mpc (km/s)^2 / solar mass


def find_table():
    # Both the research tree/finite archive and the portable row retain a single copy.
    for folder in HERE.parents:
        path = folder / "data/flow_lens_table.txt"
        if folder.name in ("release", "row_19") and path.is_file():
            return path
    raise FileNotFoundError("Supply the original Mistele et al. Table 1 with --table")


def compare(table):
    raw = table.read_bytes()
    assert sha256(raw).hexdigest() == TABLE_SHA256
    analysis = json.loads((HERE / "analysis.json").read_bytes())
    r = analysis["exact_tag_excess"]
    fractions = [r * 8.5 / 32.5, r * 32.5 / 65]
    for board in ("20_8", "80_8"):
        for f, panel in zip(
            fractions, analysis["boards"][board]["readers"].values(), strict=True
        ):
            lo, hi = panel["ordinary_equivalent"]
            assert lo <= f <= hi
    # Use every available mass bin of the combined sample inside the authors' 50–1000 kpc window.
    measurements = []
    for line in raw.decode().splitlines():
        if line[:24].strip() != "All":
            continue
        radius = float(line[25:32])
        if 50 < radius < 1000:
            entries = [
                line[start:end].strip()
                for start, end in [
                    (33 + 21 * i + 7 * j, 39 + 21 * i + 7 * j)
                    for i in range(4)
                    for j in range(3)
                ]
            ]
            for i in range(4):
                triple = entries[3 * i : 3 * i + 3]
                assert all(triple)
                measurements.append((radius, i, *map(float, triple)))
    assert len(measurements) == 40
    z = NormalDist().inv_cdf(1 - 0.05 / (2 * len(measurements)))
    cuts = {}
    for key, sigma in (("two_stat_plus_syst", 2), ("simultaneous_40_normal_95", z)):
        rows = []
        for radius, i, v, stat, syst in measurements:
            v2 = max(0, v * v - 2 * v * (sigma * stat + syst))
            optical = 1001 / 999
            baryon_cap = 2 * 10 ** LOG_MASS_UPPER[i]
            required = radius / 1000 * v2 / (G * optical * baryon_cap)
            rows.append(
                dict(
                    radius_kpc=radius,
                    bin=i + 1,
                    v_stat_syst_kms=[v, stat, syst],
                    minimum_total_in_ordinary_budgets=required,
                    partners_needed_if_linear=[
                        math.ceil(max(0, required - 1) / f) for f in fractions
                    ],
                )
            )
        at_291 = [x for x in rows if x["radius_kpc"] == 291.07]
        assert len(at_291) == 4
        cuts[key] = dict(
            sigma=sigma,
            rows=rows,
            at_291=at_291,
            exceeding_generous_single_partner=sum(
                x["minimum_total_in_ordinary_budgets"] > 1 + max(fractions)
                for x in rows
            ),
        )
    return dict(
        table_sha256=TABLE_SHA256,
        measured_source="All, mass-split combined lens sample",
        paper="https://doi.org/10.3847/2041-8213/ad54b0",
        log10_bin_upper_solar=LOG_MASS_UPPER,
        optical_mass_allowance=1001 / 999,
        ordinary_baryon_allowance=2,
        conditional_ordinary_partner_equivalents=fractions,
        one_partner_total_maximum=1 + max(fractions),
        all_conditional_stock_total_even_without_dense_subtraction=1 + (307 / 512) / 2,
        cases=cuts,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    parser.add_argument("--table", type=Path)
    args = parser.parse_args()
    data = compare(args.table or find_table())
    stored = HERE / "lensing.json"
    if args.write:
        stored.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")
    else:
        assert json.loads(json.dumps(data)) == json.loads(stored.read_bytes())
    for key, case in data["cases"].items():
        print(
            key,
            case["exceeding_generous_single_partner"],
            "/ 40 bins above the one-partner ceiling.",
            "At 291.07 kpc:",
            [round(v["minimum_total_in_ordinary_budgets"], 4) for v in case["at_291"]],
        )
