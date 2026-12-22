"""Compare two separated outer-ring readings of each eligible held SPARC galaxy."""

import argparse
from collections import defaultdict
import hashlib
from itertools import product
import json
import math
from statistics import median

from galaxies import data, SPARC, KPC_TO_M
from review import HERE, receipt


def read_rings():
    rings = defaultdict(list)
    for line in (SPARC / "table2.dat").read_text().splitlines():
        name, _, rad, v, e, gas, disk, *_ = line.split()
        g, d = float(gas), float(disk)
        rings[name].append((float(rad), float(v), float(e), g * abs(g), d * abs(d)))
    return rings


def compare_pair(lab, inner, outer, beta):
    r_i, v_i, e_i, g_i, d_i = inner
    r_o, v_o, e_o, g_o, d_o = outer
    u = (r_i / r_o) ** beta
    sg, sd = g_o - u * g_i, d_o - u * d_i
    b_i = g_i + 0.5 * d_i
    b_o = g_o + 0.5 * d_o
    inferred_excess = v_i * v_i - b_i
    result = dict(
        central_difference=v_o * v_o - b_o - u * inferred_excess,
        from_inner_kms=math.sqrt(b_o + u * inferred_excess)
        if inferred_excess >= 0 and b_o + u * inferred_excess >= 0
        else None,
    )
    # For fixed geometry, extrema in velocity occur at opposite box corners.
    # Distance, baryonic conversion and sin(i)^(-2) enter multilinearly.
    for wide, tag in ((False, "fixed"), (True, "broad")):
        inc, di = lab["inc"], lab["einc"]
        incl = (inc - di, min(inc + di, 90)) if wide else (inc,)
        distances = (
            (1 - lab["ed"] / lab["d"], 1 + lab["ed"] / lab["d"]) if wide else (1.0,)
        )
        extra = 5 if wide else 0
        vo = (max(0, v_o - 3 * e_o - extra), v_o + 3 * e_o + extra)
        vi = (max(0, v_i - 3 * e_i - extra), v_i + 3 * e_i + extra)
        values = []
        for angle, dist, fg, ml in product(
            incl,
            distances,
            (0.8, 1.2) if wide else (1.0,),
            (0.3, 0.8) if wide else (0.5,),
        ):
            projected = (
                math.sin(math.radians(inc)) / math.sin(math.radians(angle))
            ) ** 2
            baryon = dist * (fg * sg + ml * sd)
            for out, inside in ((vo[0], vi[1]), (vo[1], vi[0])):
                values.append(projected * (out**2 - u * inside**2) - baryon)
        result[tag] = [min(values), max(values)]
        # A positive common amplitude and a single explicit nuisance setting
        # certify both radii. An excluded difference precludes every setting.
        witness = None
        if min(values) <= 0 <= max(values):
            for angle, dist, fg, ml in product(
                (inc, *incl),
                (1.0, *distances),
                (1.0, 0.8, 1.2) if wide else (1.0,),
                (0.5, 0.3, 0.8) if wide else (0.5,),
            ):
                projected = (
                    math.sin(math.radians(inc)) / math.sin(math.radians(angle))
                ) ** 2
                bi = dist * (fg * g_i + ml * d_i)
                bo = dist * (fg * g_o + ml * d_o)
                lo = max(
                    0.0, projected * vo[0] ** 2 - bo, u * (projected * vi[0] ** 2 - bi)
                )
                hi = min(projected * vo[1] ** 2 - bo, u * (projected * vi[1] ** 2 - bi))
                if hi >= lo:
                    witness = dict(
                        inclination=angle,
                        catalogue_projection_squared=projected,
                        distance_ratio=dist,
                        gas_scale=fg,
                        stellar=ml,
                        outer_squared_excess=(lo + hi) / 2,
                    )
                    break
            assert witness is not None, (
                "Difference allowed but positive joint feasibility unresolved."
            )
        result[tag + "_witness"] = witness
    return result


def summary(rows):
    result = {"n": len(rows)}
    if not rows:
        return result
    for name in ("linear_enclosed", "constant_enclosed"):
        panels = [r[name] for r in rows]
        errors = [
            abs(r[name]["from_inner_kms"] - r["outer"][1])
            for r in rows
            if r[name]["from_inner_kms"] is not None
        ]
        result[name] = dict(
            median_abs_squared_speed_difference=median(
                abs(p["central_difference"]) for p in panels
            ),
            inner_positive=len(errors),
            median_abs_predicted_speed_error=median(errors) if errors else None,
            fixed_difference_contains_zero=sum(
                p["fixed"][0] <= 0 <= p["fixed"][1] for p in panels
            ),
            broad_difference_contains_zero=sum(
                p["broad"][0] <= 0 <= p["broad"][1] for p in panels
            ),
        )
    for tag in ("additive", "quadrature"):
        result[tag + "_normalization_fixed_at_both"] = sum(
            all(pair[2] for pair in r["from_development"][tag]) for r in rows
        )
    return result


def run():
    rings = read_rings()
    sky = json.loads((HERE / "astronomy.json").read_bytes())
    rd = {
        line[:11].strip(): float(line[71:76])
        for line in (SPARC / "table1.dat").read_text().splitlines()
    }
    eligible = []
    for r in data():
        if r["train"]:
            continue
        n = r["name"]
        outer = max(rings[n])
        candidates = [
            i
            for i in rings[n]
            if 4 * rd[n] <= i[0] <= 0.8 * outer[0]
            and 0 < (i[3] + 0.5 * i[4]) * 1e6 / (i[0] * KPC_TO_M) <= 1.2e-11
        ]
        if not candidates:
            continue
        inner = min(candidates)
        mass = 1.33 * r["hi"] + 0.5 * r["lum"]
        held = {}
        for tag in ("additive", "quadrature"):
            c = sky[tag]["normalization_from_development"]
            exponent = sky[tag]["exponent"]
            held[tag] = []
            for _, v, e, g, d in (inner, outer):
                prediction = math.sqrt(g + 0.5 * d + c * mass**exponent)
                held[tag].append([prediction, v, abs(prediction - v) <= 3 * e])
        eligible.append(
            dict(
                name=n,
                inner=inner,
                outer=outer,
                ratio=outer[0] / inner[0],
                both_beyond_hi=0 < r["r_hi"] <= inner[0],
                linear_enclosed=compare_pair(r, inner, outer, 0),
                constant_enclosed=compare_pair(r, inner, outer, 1),
                from_development=held,
            )
        )
    return dict(
        design_sha256=hashlib.sha256(
            (HERE / "RADIAL_DESIGN.md").read_bytes()
        ).hexdigest(),
        table2_sha256=hashlib.sha256((SPARC / "table2.dat").read_bytes()).hexdigest(),
        rows=eligible,
        summaries={
            k: summary(s)
            for k, s in (
                ("all", eligible),
                ("factor_two", [r for r in eligible if r["ratio"] >= 2]),
                ("both_beyond_hi", [r for r in eligible if r["both_beyond_hi"]]),
            )
        },
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    result = run()
    receipt("two-radii.json", result, cli.parse_args().write)
    print("Within-galaxy comparison", result["summaries"])
