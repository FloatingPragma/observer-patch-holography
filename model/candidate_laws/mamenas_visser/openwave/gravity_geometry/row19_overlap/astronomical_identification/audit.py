"""Independently reconstruct public word laws, galaxy membership and error intervals."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
import json
import math
from statistics import median

from review import HERE, ROOT


def verify_counts():
    caps = json.loads((HERE / "product-caps.json").read_bytes())
    control = json.loads((HERE / "mark-control.json").read_bytes())
    # The single-cap word polynomial is in the two observed coordinates
    # (coincidence count, signed action). Powers give all joint frequencies.
    n = caps["n_per_arm"]
    for lab in caps["laboratories"]:
        for arm, sign in zip(lab["raw_histograms"], (-1, 1)):
            t = F(sign, 24)
            base = {
                (0, -1): (F(4, 9) + t) / 2,
                (0, 0): F(1, 2),
                (0, 1): (F(1, 9) + t) / 2,
                (1, 0): F(2, 9) - t,
            }
            distribution = {(0, 0): F(1)}
            # Under 4×sum((k+1)^2) comparisons, Bernstein controls every
            # observed cell, including exact zeros, with joint coverage ≥99%.
            log_bound = math.log(
                2 * 4 * sum((k + 1) ** 2 for k in [1, 2, 4, 8, 16]) / 0.01
            )
            for k in range(1, 17):
                next_law = Counter()
                for (m, w), p in distribution.items():
                    for (a, b), q in base.items():
                        next_law[m + a, w + b] += p * q
                distribution = next_law
                if str(k) not in arm:
                    continue
                exact = dict(distribution)
                assert sum(exact.values()) == 1
                measured = {(m, w): c for m, w, c in arm[str(k)]}
                assert sum(measured.values()) == n and set(measured) <= set(exact)
                for word, probability in exact.items():
                    p = float(probability)
                    bound = (
                        math.sqrt(2 * n * p * (1 - p) * log_bound) + 2 * log_bound / 3
                    )
                    assert abs(measured.get(word, 0) - n * p) <= bound, (k, word)
                mean = sum(w * p for (m, w), p in exact.items())
                variance = sum(w * w * p for (m, w), p in exact.items()) - mean**2
                assert mean == -F(k, 6) and variance == k * (F(1, 4) + t)
    marks = control["gates"]
    assert marks["native"]["calibration_negative"][2] == 0
    assert marks["fair"]["delta_collar"] == 0
    for arm in range(2):
        native = marks["native"]["arms"][arm]
        fair = marks["fair"]["arms"][arm]
        assert abs(native["variance"] - fair["variance"]) < 0.001
        assert (
            native["counts_positive_negative"][2][1]
            == 0
            < fair["counts_positive_negative"][2][1]
        )
    assert abs(marks["native"]["delta_collar"] - math.log(2) / 12) < 0.0002


def near(a, b):
    assert math.isclose(a, b, rel_tol=2e-9, abs_tol=1e-9), (a, b)


def verify_astronomy():
    sky = json.loads((HERE / "astronomy.json").read_bytes())
    assert sky["design_sha256"] == sha256((HERE / "DESIGN.md").read_bytes()).hexdigest()
    for path, digest in sky["reference_sha256"].items():
        assert sha256((ROOT / path).read_bytes()).hexdigest() == digest
    data = ROOT / "code/cosmology/rar_deep_regime/data"
    # Reverse the analysers' parsers. Read Table 2 by published fixed columns
    # and Table 1 as whitespace fields.
    rings = defaultdict(list)
    for line in (data / "table2.dat").read_text().splitlines():
        rings[line[:11].strip()].append(
            tuple(
                float(line[a - 1 : b])
                for a, b in [(20, 25), (27, 32), (34, 38), (40, 45), (47, 52), (54, 59)]
            )
        )
    catalog = {}
    for line in (data / "table1.dat").read_text().splitlines():
        row = line.split()
        name = row[0]
        d, ed, i, ei, lum, rd, hi = map(
            float, (row[2], row[3], row[5], row[6], row[7], row[11], row[13])
        )
        radius, v, e, g, disk, _ = max(rings[name])
        fixed_b = g * abs(g) + 0.5 * disk**2
        if (
            int(row[17]) in (1, 2)
            and i >= 30
            and lum > 0
            and rd > 0
            and radius >= 4 * rd
            and not any(x[-1] for x in rings[name])
            and 0 < fixed_b / radius <= 1.2e-11 * 3.085677581491367e13
        ):
            catalog[name] = (d, ed, i, ei, lum, hi, v, e, g, disk)
    for tag, power in (("additive", 1), ("quadrature", 0.5)):
        panel = sky[tag]
        assert {r["name"] for r in panel["rows"]} == set(catalog)
        training = []
        held = []
        for r in panel["rows"]:
            name = r["name"]
            d, ed, i, ei, lum, hi, v, e, g, disk = catalog[name]
            training_flag = (
                int.from_bytes(sha256(name.encode()).digest()[:1], "big") % 2
            )
            assert training_flag == (r["sample"] == "development")
            f = 1.33 * hi + 0.5 * lum
            b = g**2 + 0.5 * disk**2
            if training_flag:
                training.append((v**2 - b) / f**power)
            else:
                held.append(r)
            # Independently enumerate all parameter corners using an inclination
            # extremum at 90 degrees if the high endpoint reaches edge-on.
            values = []
            for dist, inc, gas, ml, velocity in product(
                [d - ed, d + ed],
                [i - ei, min(90, i + ei)],
                [0.8, 1.2],
                [0.3, 0.8],
                [max(0, v - 3 * e - 5), v + 3 * e + 5],
            ):
                v_projected = (
                    velocity * math.sin(math.radians(i)) / math.sin(math.radians(inc))
                )
                scaled_m = (1.33 * hi * gas + ml * lum) * (dist / d) ** 2
                scaled_b = (gas * g**2 + ml * disk**2) * (dist / d)
                values.append((v_projected**2 - scaled_b) / scaled_m**power)
            near(r["broad"][0], max(0, min(values)))
            near(r["broad"][1], max(values))
            lower = max(0.0, max(0, v - 3 * e) ** 2 - b) / f**power
            near(r["fixed"][0], lower)
            near(r["fixed"][1], ((v + 3 * e) ** 2 - b) / f**power)
        c = median(training)
        near(c, panel["normalization_from_development"])
        for r in held:
            near(
                r["predicted_kms"],
                math.sqrt(r["baryon_v_squared"] + c * r["mass_1e9_msun"] ** power),
            )
        subset = panel["subsets"]["held"]
        for band in ("fixed", "broad"):
            assert subset[band + "_admits_calibration"] == sum(
                r[band][0] <= c <= r[band][1] for r in held
            )
            edges = [r[band][0] for r in held] + [r[band][1] for r in held]
            assert subset[band + "_any_normalization"][
                "largest_simultaneous_subset"
            ] == max(
                sum(r[band][0] <= x <= r[band][1] for r in held)
                for x in edges
                if x >= 0
            )
        e = median(abs(r["predicted_kms"] - r["measured_kms"]) for r in held)
        near(e, subset["median_abs_speed_error"])
        lens = json.loads(
            (
                ROOT / "code/cosmology/rar_deep_regime/compensation/inputs.json"
            ).read_bytes()
        )["mistele_all"]["outer"]
        for optical, (v, stat, sys) in zip(
            panel["optical"], lens["v_stat_syst_kms"], strict=True
        ):
            for delta, key, accepted in (
                (0, "any_positive_weighted_mass_in_bin", "bin_overlap"),
                (0.1, "mass_bin_expanded_point_one_dex", "broad_overlap"),
            ):
                lo, hi = optical["log10_mass_bin"]
                m1, m2 = 10 ** (lo - delta), 10 ** (hi + delta)
                bounds = [
                    math.sqrt(
                        c * (m / 1e9) ** power + 4.300917270e-6 * m / lens["radius_kpc"]
                    )
                    for m in (m1, m2)
                ]
                for calculated, stored in zip(bounds, optical[key]):
                    near(calculated, stored)
                assert optical[accepted] == (
                    bounds[0] <= v + 2 * stat + sys and bounds[1] >= v - 2 * stat - sys
                )


def verify_radial():
    sky = json.loads((HERE / "two-radii.json").read_bytes())
    assert (
        sky["design_sha256"]
        == sha256((HERE / "RADIAL_DESIGN.md").read_bytes()).hexdigest()
    )
    for row in sky["rows"]:
        for expo, tag in enumerate(("linear_enclosed", "constant_enclosed")):
            panel = row[tag]
            r = row["inner"][0] / row["outer"][0]
            for band, extra in (("fixed", 0), ("broad", 5)):
                witness = panel[band + "_witness"]
                assert (witness is not None) == (panel[band][0] <= 0 <= panel[band][1])
                if witness is None:
                    continue
                for peak, excess in zip(
                    ("inner", "outer"),
                    (
                        witness["outer_squared_excess"] / r**expo,
                        witness["outer_squared_excess"],
                    ),
                ):
                    _, v, e, g, d = row[peak]
                    ordinary = witness["distance_ratio"] * (
                        witness["gas_scale"] * g + witness["stellar"] * d
                    )
                    recovered = math.sqrt(
                        (ordinary + excess) / witness["catalogue_projection_squared"]
                    )
                    assert (
                        max(0, v - 3 * e - extra) - 1e-7
                        <= recovered
                        <= v + 3 * e + extra + 1e-7
                    )


def verify_mass_moment():
    weights_data = json.loads((HERE / "lens-weights.json").read_bytes())["rows"]
    predictions = json.loads((HERE / "matched-lensing.json").read_bytes())
    sky = json.loads((HERE / "astronomy.json").read_bytes())
    for pop, panels in predictions.items():
        samples = weights_data[pop]
        for j, row in enumerate(panels):
            unnormalized = [vals[2][j] ** -2 for vals in samples]
            w = [n / sum(unnormalized) for n in unnormalized]
            lo, hi = [
                10 ** ((m - 9) / 4)
                for m in sky["quadrature"]["optical"][j]["log10_mass_bin"]
            ]
            tv = row["radial_weight_tv_bound"]
            for tag, comparison in row["linear_bounds"].items():
                c = sky[tag]["normalization_from_development"]
                for sign, result in zip((-1, 1), comparison["kms"]):
                    edge = hi if sign > 0 else lo
                    mass_sqrt = edge**2
                    factors = [
                        math.sqrt(
                            c * (mass_sqrt if tag == "additive" else 1)
                            + 4300.917270 * mass_sqrt / (sample[0] - sign * 0.005)
                        )
                        for sample in samples
                    ]
                    target = 10 ** (
                        (row["effective_logmass"] - 9 + sign * 0.005) / 4
                    ) + sign * tv * (hi - lo)
                    # Enumerate all vertices of the interval box cut by its mean,
                    # independently of the greedy solver in lens_stack.py.
                    values = []
                    for free in range(len(w)):
                        for bits in product((lo, hi), repeat=len(w) - 1):
                            x = list(bits)
                            x.insert(free, 0)
                            x[free] = (target - sum(a * b for a, b in zip(w, x))) / w[
                                free
                            ]
                            if lo <= x[free] <= hi:
                                values.append(
                                    sum(a * b * f for a, b, f in zip(w, x, factors))
                                )
                    extremum = max(values) if sign > 0 else min(values)
                    tolerance = tv * (max(factors) * hi - min(factors) * lo)
                    near(result, extremum + sign * tolerance)


if __name__ == "__main__":
    verify_counts()
    verify_astronomy()
    verify_radial()
    verify_mass_moment()
    print(
        "Verified product word distributions, changed comparator, 74 galaxy records, both orbit transfers, 19 two-radius comparisons and four last-radius and eight matched lensing stacks."
    )
