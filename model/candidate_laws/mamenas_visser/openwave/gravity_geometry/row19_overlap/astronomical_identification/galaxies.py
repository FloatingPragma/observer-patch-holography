"""Transfer two source-composition laws from visible SPARC matter to held orbits and lensing."""

import argparse
from collections import defaultdict
import hashlib
import json
import math

import numpy as np
from review import HERE, ROOT, receipt

SPARC = ROOT / "code/cosmology/rar_deep_regime/data"
LENSES = ROOT / "code/cosmology/rar_deep_regime/compensation/inputs.json"
KPC_TO_M = 3.085677581491367e19
G_KPC = 4.300917270e-6  # kpc (km/s)^2 per solar mass


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def data():
    rings = defaultdict(list)
    for line in (SPARC / "table2.dat").read_text().splitlines():
        row = line.split()
        rings[row[0]].append([float(i) for i in row[2:]])
    selected = []
    for line in (SPARC / "table1.dat").read_text().splitlines():
        name = line[:11].strip()

        def read(a, b):
            return float(line[a - 1 : b])

        d, ed = read(16, 21), read(23, 27)
        inc, einc = read(31, 34), read(36, 39)
        lum = read(41, 47)
        r_disk = read(72, 76)
        hi = read(87, 93)
        r_hi = read(94, 99)
        qual = int(read(113, 115))
        r, v, e, gas, disk, _, _, _ = max(rings[name], key=lambda x: x[0])
        grav = (gas * abs(gas) + 0.5 * disk * abs(disk)) * 1e6 / (r * KPC_TO_M)
        if (
            qual > 2
            or inc < 30
            or any(t[5] != 0 for t in rings[name])
            or lum <= 0
            or r_disk <= 0
            or r < 4 * r_disk
            or not 0 < grav <= 1.2e-11
        ):
            continue
        # These signs ensure the model's total predicted speed increases with
        # distance and each baryon coefficient. Bounds use matched corners.
        if min(gas, disk, hi) < 0 or d <= ed:
            raise ValueError(
                f"Conservative monotonic interval reduction unavailable for {name}"
            )
        train = bool(hashlib.sha256(name.encode("ascii")).digest()[0] & 1)
        selected.append(
            dict(
                name=name,
                train=train,
                r=r,
                v=v,
                e=e,
                gas=gas,
                disk=disk,
                d=d,
                ed=ed,
                inc=inc,
                einc=einc,
                lum=lum,
                hi=hi,
                r_hi=r_hi,
                gbar=grav,
            )
        )
    return selected


def components(row, distance_ratio, gas_scale, stellar):
    r = row
    mass = distance_ratio**2 * (1.33 * gas_scale * r["hi"] + stellar * r["lum"])
    baryon = distance_ratio * (gas_scale * r["gas"] ** 2 + stellar * r["disk"] ** 2)
    return mass, baryon


def coefficient(row, alpha, wide):
    if wide:
        low = components(row, 1 - row["ed"] / row["d"], 0.8, 0.3)
        high = components(row, 1 + row["ed"] / row["d"], 1.2, 0.8)
        incl = np.deg2rad(
            [row["inc"], row["inc"] - row["einc"], min(90.0, row["inc"] + row["einc"])]
        )
        proj_lo, proj_hi = np.sin(incl[0]) / np.sin(incl[[2, 1]])
        extra = 5.0
    else:
        low = high = components(row, 1.0, 1.0, 0.5)
        proj_lo = proj_hi = 1.0
        extra = 0.0
    v_low = max(0, row["v"] - 3 * row["e"] - extra) * proj_lo
    v_hi = (row["v"] + 3 * row["e"] + extra) * proj_hi
    # These endpoints exactly characterize intersection with the interval for C>=0.
    # An upper endpoint below zero represents an empty physical interval.
    return [
        max(0.0, float((v_low**2 - high[1]) / high[0] ** alpha)),
        float((v_hi**2 - low[1]) / low[0] ** alpha),
    ]


def coverage(rows, key):
    allowed = [(r["name"], *r[key]) for r in rows]
    if not allowed:
        return None
    candidates = sorted({v for _, lo, _ in allowed for v in (lo,)})
    max_count = max(sum(lo <= v <= hi for _, lo, hi in allowed) for v in candidates)
    low = max(allowed, key=lambda r: r[1])
    high = min(allowed, key=lambda r: r[2])
    return dict(
        count=len(rows),
        largest_simultaneous_subset=max_count,
        joint_lower=[low[0], low[1]],
        joint_upper=[high[0], high[2]],
        common_exists=low[1] <= high[2],
    )


def optical(c, alpha):
    r = json.loads(LENSES.read_text())["mistele_all"]["outer"]
    radius = r["radius_kpc"]
    assert radius == 291.07
    # Mistele et al. Table 2. These are 50–300 kpc effective square-root masses.
    # Table 1 is a particular radius and a different power calls for a different moment.
    # Full mass-bin bounds below avoid either substitution using positive stacking weights.
    effective = [10.10, 10.66, 10.96, 11.29]
    edges = [9.0, 10.5, 10.8, 11.1, 11.5]

    def speed(logmass):
        m = 10**logmass
        return math.sqrt(G_KPC * m / radius + c * (m / 1e9) ** alpha)

    results = []
    for j, (v, stat, syst) in enumerate(r["v_stat_syst_kms"]):
        # Authors supply both errors in velocity units after deprojection.
        observed = [max(0.0, v - 2 * stat - syst), v + 2 * stat + syst]
        br = [speed(edges[j]), speed(edges[j + 1])]
        generous = [speed(edges[j] - 0.1), speed(edges[j + 1] + 0.1)]

        def intersects(g):
            return max(observed[0], g[0]) <= min(observed[1], g[1])

        results.append(
            dict(
                log10_mass_bin=edges[j : j + 2],
                effective_log_mass=effective[j],
                effective_mass_proxy=speed(effective[j]),
                observed_kms=v,
                statistical=stat,
                deprojection_systematic=syst,
                observation_band=observed,
                any_positive_weighted_mass_in_bin=br,
                bin_overlap=intersects(br),
                mass_bin_expanded_point_one_dex=generous,
                broad_overlap=intersects(generous),
            )
        )
    return results


def assess(source, alpha):
    train = []
    for row in source:
        m, b = components(row, 1, 1, 0.5)
        if row["train"]:
            train.append((row["v"] ** 2 - b) / m**alpha)
    c = max(0.0, float(np.median(train)))
    rows = []
    for row in source:
        m, b = components(row, 1, 1, 0.5)
        pred = math.sqrt(b + c * m**alpha)
        rows.append(
            dict(
                name=row["name"],
                sample="development" if row["train"] else "held",
                radius_kpc=row["r"],
                mass_1e9_msun=m,
                baryon_v_squared=b,
                measured_kms=row["v"],
                error_kms=row["e"],
                predicted_kms=pred,
                beyond_hi=row["r_hi"] > 0 and row["r"] >= row["r_hi"],
                fixed=coefficient(row, alpha, False),
                broad=coefficient(row, alpha, True),
            )
        )

    def summary(sample):
        return dict(
            count=len(sample),
            median_abs_speed_error=float(
                np.median([abs(r["predicted_kms"] - r["measured_kms"]) for r in sample])
            ),
            fixed_admits_calibration=sum(
                r["fixed"][0] <= c <= r["fixed"][1] for r in sample
            ),
            broad_admits_calibration=sum(
                r["broad"][0] <= c <= r["broad"][1] for r in sample
            ),
            fixed_any_normalization=coverage(sample, "fixed"),
            broad_any_normalization=coverage(sample, "broad"),
        )

    subsets = {
        s: summary([r for r in rows if r["sample"] == s])
        for s in ("development", "held")
    }
    subsets["held_beyond_hi"] = summary(
        [r for r in rows if r["sample"] == "held" and r["beyond_hi"]]
    )
    return dict(
        exponent=alpha,
        normalization_from_development=c,
        subsets=subsets,
        rows=rows,
        optical=optical(c, alpha),
    )


def run():
    rows = data()
    result = dict(
        reference_sha256={
            str(i.relative_to(ROOT)): sha(i)
            for i in [SPARC / "table1.dat", SPARC / "table2.dat", LENSES]
        },
        design_sha256=sha(HERE / "DESIGN.md"),
        eligible=len(rows),
        additive=assess(rows, 1.0),
        quadrature=assess(rows, 0.5),
    )
    return result


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    result = run()
    receipt("astronomy.json", result, cli.parse_args().write)
    for tag in ("additive", "quadrature"):
        r = result[tag]
        print(
            tag,
            "development C",
            r["normalization_from_development"],
            "held",
            r["subsets"]["held"],
            "lens",
            [
                (
                    round(v["effective_mass_proxy"], 2),
                    v["bin_overlap"],
                    v["broad_overlap"],
                )
                for v in r["optical"]
            ],
        )
