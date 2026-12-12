"""Conditional circular speeds and exact tests of single-input acceleration laws."""

import argparse
import csv
import hashlib
import io
import json
from collections import defaultdict
from fractions import Fraction
from math import exp, expm1, gcd, log10, pi, radians, sin, sqrt
from pathlib import Path
from runpy import run_path
from statistics import mean, median
from typing import NamedTuple

HERE = Path(__file__).resolve().parent
COSMOLOGY = HERE.parents[5] / "code/cosmology"
DATA = COSMOLOGY / "rar_deep_regime/data"
SCREEN = COSMOLOGY / "level202_screen/discrete_spherical_refinement.py"
RECORDS = HERE.parents[1] / "experiments/shared_source_closure/retained-records.json"
PINS = {
    "table1.dat": "86771a7f9f7af768ba7932dc57c6a9d81de16a287d98f4cd49bd2b4fb2a42c5c",
    "table2.dat": "7d027e515441c6b4ebbf6aadee0327e6ad81156c4e8b151af2f6d62cb44c3962",
}
KPC = 3.085677581491367e19
REF = 1.2e-10
MODELS = ("baryons", "unscreened", "retention", "empirical")
WIDTHS = ((1, 0), (3, 0), (5, 0), (5, 5), (5, 10))


class Geometry(NamedTuple):
    distance: float
    distance_error: float
    inclination: float
    inclination_error: float
    quality: int

    def selected(self):
        return self.quality <= 2 and self.inclination >= 30

    def factors(self):
        """Extrema of sqrt(D/D0) sin(i)/sin(i0), with the mass templates fixed."""
        d, de, i, ie, _ = self
        lo = sqrt(max(0, 1 - 2 * de / d)) * sin(radians(max(0, i - 2 * ie)))
        hi = sqrt(1 + 2 * de / d) * sin(radians(min(90, i + 2 * ie)))
        return lo / sin(radians(i)), hi / sin(radians(i))


class Ring(NamedTuple):
    # Integers in hundredths of kpc or km/s. Terms are signed squared speeds.
    radius: int
    speed: int
    error: int
    terms: tuple[int, int, int]

    def baryons(self):
        return dot(self.terms, (10, 5, 7)) / 100000

    def bounds(self, k, extra):
        width = k * self.error + 100 * extra
        return max(0, self.speed - width) ** 2, (self.speed + width) ** 2


def dot(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def catalogue():
    if any(digest(DATA / file) != pin for file, pin in PINS.items()):
        raise ValueError("SPARC input mismatch")
    meta = {}
    data = defaultdict(list)
    for line in (DATA / "table1.dat").read_text().splitlines():
        meta[line[:11].strip()] = Geometry(
            float(line[15:21]),
            float(line[22:27]),
            float(line[30:34]),
            float(line[35:39]),
            int(line[112:115]),
        )
    for line in (DATA / "table2.dat").read_text().splitlines():
        name, dist, *values = line.split()
        if float(dist) != meta[name].distance:
            raise ValueError(f"Inconsistent distance for {name}")
        # The six fields each have two decimal places.
        r, v, e, *components = [int(x.replace(".", "")) for x in values[:6]]
        data[name].append(Ring(r, v, e, tuple(x * abs(x) for x in components)))
    if (
        data.keys() != meta.keys()
        or len(data) != 175
        or sum(map(len, data.values())) != 3391
    ):
        raise ValueError("Incomplete input")
    return meta, data


def calibration():
    evidence = json.loads(RECORDS.read_bytes())
    source = evidence["signed_recovery"]
    j = -2 * Fraction(source["positive_tangent_error_derivative"])
    if j != Fraction(1, 66) or j != Fraction(source["positive_tangent_charge_in_ln2"]):
        raise ValueError("Changed signed contrast")
    for entry in evidence["retention"]:
        q = 1 - Fraction(entry["retention"])
        for key, survival in (("one", q), ("duplicate", q), ("independent", q * q)):
            coeff = entry[key]["entropy_derivative_log_coefficients"]
            if Fraction(coeff.get("2", 0)) != survival * j:
                raise ValueError("Inconsistent informative-message charge")
    R = float(run_path(str(SCREEN))["report"]()["level202"]["R_dS_m"])
    return 299792458**2 / (2 * pi * R), evidence["manifests"]


def forecasts(radius_kpc, baryon_sq, scale):
    """Only mass-model columns and supplied constants enter, no kinematics."""
    if baryon_sq <= 0:
        return None
    b = baryon_sq * 1e6 / (radius_kpc * KPC)
    excess = sqrt(scale / b)
    return {
        "baryons": sqrt(baryon_sq),
        "unscreened": sqrt(baryon_sq * (1 + excess)),
        "retention": sqrt(baryon_sq * (1 + excess * exp(-b / scale))),
        "empirical": sqrt(baryon_sq / (-expm1(-sqrt(b / REF)))),
    }


def primitive(point):
    scale = gcd(*point)
    return tuple(t // scale for t in point)


def clip(vertices, normal):
    """Intersect with normal.w >= 0 using homogeneous integer coordinates."""
    result = []
    for a, b in zip(vertices, vertices[1:] + vertices[:1]):
        fa, fb = dot(a, normal), dot(b, normal)
        if fa >= 0:
            result.append(a)
        if fa * fb < 0:
            result.append(
                primitive(tuple(abs(fb) * x + abs(fa) * y for x, y in zip(a, b)))
            )
    return list(dict.fromkeys(result))


def constraints(rows, k, extra, order_only):
    """For each separated acceleration pair return a homogeneous half-space."""
    for i, ring in enumerate(rows):
        yield ring.terms, True, (i, i)
    bounds = [r.bounds(k, extra) for r in rows]
    for i, a in enumerate(rows):
        low = bounds[i][0]
        for j, b in enumerate(rows):
            high = bounds[j][1]
            if low * b.radius <= high * a.radius:
                continue
            p, q = (b.radius, a.radius) if order_only else (high, low)
            normal = tuple(p * x - q * y for x, y in zip(a.terms, b.terms))
            yield normal, order_only, (i, j)


def solve(rows, k, extra, order_only=False):
    """Return a strictly positive input at every ring or infeasibility."""
    vertices = [(1, 0, 0), (0, 1, 0), (0, 0, 1)]
    strict = []
    fixed = True
    for normal, is_strict, pair in constraints(rows, k, extra, order_only):
        fixed &= dot(normal, (10, 5, 7)) >= int(is_strict)
        if is_strict:
            strict.append((normal, pair))
        vertices = clip(vertices, normal)
        if not vertices:
            return False, None
    # This normalized positive combination is in the relative interior,
    # including when the polygon collapses to a segment or point.
    w = primitive(tuple(map(sum, zip(*vertices))))
    if any(dot(normal, w) <= 0 for normal, _ in strict):
        return False, None
    return fixed, w


def pair_floor(rows, k):
    """Largest extra speed error forced by a reversed order for every mixture."""
    best = None
    for a in rows:
        for b in rows:
            if all(x * b.radius <= y * a.radius for x, y in zip(a.terms, b.terms)):
                x, y = sqrt(a.radius), sqrt(b.radius)
                gap = (
                    ((a.speed - k * a.error) * y - (b.speed + k * b.error) * x)
                    / (x + y)
                    / 100
                )
                if gap > 0 and (best is None or gap > best[0]):
                    best = gap, a.radius / 100, b.radius / 100
    if best:
        return dict(
            km_s=round(best[0], 7),
            higher_observed_kpc=best[1],
            lower_observed_kpc=best[2],
        )


def shapes(groups):
    reports = {}
    for k, extra in WIDTHS:
        cases = {}
        for name, rows in groups.items():
            fixed, witness = solve(rows, k, extra)
            ordered, order_witness = solve(rows, k, extra, order_only=True)
            if witness and not order_witness:
                raise ValueError("The stronger law requires the order condition")
            cases[name] = dict(
                fixed=fixed,
                weights=witness,
                fixed_order=ordered,
                order_weights=order_witness,
            )
        reports[f"{k}e+{extra}"] = {
            "infeasible": {
                col: sum(not case[col] for case in cases.values())
                for col in ("fixed", "weights", "fixed_order", "order_weights")
            },
            "galaxies": cases,
        }
    return reports


def score(groups, law):
    # Equal weight per galaxy for both RMS summaries.
    stats = defaultdict(list)
    errors = []
    covered = {k: [0, 0] for k in (1, 3, 5)}
    box = 0
    for records in groups.values():
        delta = [p[law] - r.speed / 100 for r, p, geo in records]
        logs = [2 * log10(p[law] / (r.speed / 100)) for r, p, geo in records]
        stats["km_s"].append(mean(d * d for d in delta))
        stats["dex"].append(mean(v * v for v in logs))
        errors.extend(delta)
        for k in covered:
            success = [
                abs(d) <= k * r.error / 100 for d, (r, _, _) in zip(delta, records)
            ]
            covered[k][0] += sum(success)
            covered[k][1] += all(success)
        # Each galaxy needs a SINGLE distance and inclination factor.
        lo, hi = records[0][2].factors()
        for r, p, _ in records:
            lo = max(lo, (r.speed - 5 * r.error) / (100 * p[law]))
            hi = min(hi, (r.speed + 5 * r.error) / (100 * p[law]))
        box += lo <= hi
    return {
        "equal_galaxy_rms": {key: round(sqrt(mean(x)), 7) for key, x in stats.items()},
        "ring_median_signed_km_s": round(median(errors), 6),
        "ring_median_absolute_km_s": round(median(map(abs, errors)), 6),
        "coverage_rings_and_complete_curves": covered,
        "curves_within_5_errors_allowing_common_geometry": box,
    }


def envelope(groups, geometry=False):
    """Grant arbitrary attenuation at each ring, with one common geometry factor."""
    failed = {}
    below, above = 0, 0
    for name, records in groups.items():
        lo, hi = records[0][2].factors() if geometry else (1.0, 1.0)
        left, right = (lo, None), (hi, None)
        for ring, p, _ in records:
            low = max(0, ring.speed - 5 * ring.error) / (100 * p["unscreened"])
            high = (ring.speed + 5 * ring.error) / (100 * p["baryons"])
            above += low > hi
            below += high < lo
            if low > left[0]:
                left = low, ring.radius / 100
            if high < right[0]:
                right = high, ring.radius / 100
        if left[0] > right[0]:
            failed[name] = dict(min_scale_at_kpc=left, max_scale_at_kpc=right)
    return dict(
        rings_too_fast=above,
        rings_too_slow=below,
        excluded_galaxies=len(failed),
        conflicts=failed,
    )


def sensitivities(groups):
    # Retrospective stratification motivated by the optical extinction warning
    # of Spekkens & Giovanelli for the nearly edge-on subsample.
    results = {}
    for label, keep in [
        ("all", lambda r, g: True),
        ("i_below_83", lambda r, g: g.inclination < 83),
        ("deep", lambda r, g: r.baryons() * 1e8 / (r.radius * KPC) < REF / 10),
    ]:
        subset = {
            name: [(r, p, g) for r, p, g in records if keep(r, g)]
            for name, records in groups.items()
        }
        subset = {name: records for name, records in subset.items() if records}
        results[label] = dict(
            galaxies=len(subset),
            rings=sum(map(len, subset.values())),
            scores={m: score(subset, m) for m in MODELS},
            free_retention_5e=envelope(subset),
            free_retention_5e_common_geometry=envelope(subset, True),
        )
    return results


def produce():
    scale, manifests = calibration()
    meta, data = catalogue()
    sample, predictions = defaultdict(list), defaultdict(list)
    buf = io.StringIO()
    writer = csv.writer(buf, lineterminator="\n")
    writer.writerow(
        [
            "galaxy",
            "radius_kpc",
            "selection",
            "speed_km_s",
            "error_km_s",
            "signed_baryon_v2_km2_s2",
            "g_bar_m_s2",
        ]
        + [m + "_km_s" for m in MODELS]
        + [
            "retention_minus_baryons_km_s",
            "observed_minus_baryons_km_s",
            "observed_minus_retention_km_s",
            "projected_half_split_km_s",
            "geometry_low_km_s",
            "geometry_high_km_s",
        ]
    )
    unsupported = []
    for name, rows in sorted(data.items()):
        geo = meta[name]
        for ring in rows:
            r, v, e = ring.radius / 100, ring.speed / 100, ring.error / 100
            b = ring.baryons()
            p = forecasts(r, b, scale)
            label = "selected" if geo.selected() else "quality_or_inclination"
            values = [""] * 10
            if p is None:
                label = "outward_baryons"
                unsupported.append([name, r])
            else:
                u = p["retention"]
                lo, hi = geo.factors()
                values = [
                    round(x, 6)
                    for x in (
                        *(p[m] for m in MODELS),
                        u - p["baryons"],
                        v - p["baryons"],
                        v - u,
                        u * sin(radians(geo.inclination)),
                        u * lo,
                        u * hi,
                    )
                ]
                if geo.selected():
                    predictions[name].append((ring, p, geo))
                    sample[name].append(ring)
            writer.writerow(
                [name, r, label, v, e, b, f"{b * 1e6 / (r * KPC):.10g}", *values]
            )
    checks = sensitivities(predictions)
    conflicts = {
        name: gap for name, rows in sample.items() if (gap := pair_floor(rows, 5))
    }
    summary = dict(
        scope="Retrospective conditional transfers. No galactic source identification.",
        release_manifests=manifests,
        inputs={
            p.name: digest(p)
            for p in [DATA / name for name in PINS]
            + [SCREEN, RECORDS, HERE / "DESIGN.md"]
        },
        assumed_scale_m_s2=scale,
        sample_galaxies=len(sample),
        sample_rings=sum(map(len, sample.values())),
        outward_inputs=unsupported,
        scores=checks["all"].pop("scores"),
        sensitivities=checks,
        unavoidable_pair_allowances_after_five_errors=conflicts,
        shape=shapes(sample),
    )
    return {
        "rings.csv": buf.getvalue(),
        "results.json": json.dumps(summary, indent=2, allow_nan=False) + "\n",
    }, summary


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--write", action="store_true", help="regenerate both data products"
    )
    parser.add_argument(
        "--require-coverage",
        action="store_true",
        help="also require coverage of all selected speeds within five errors",
    )
    args = parser.parse_args()
    files, summary = produce()
    for name, content in files.items():
        if args.write:
            (HERE / name).write_bytes(content.encode())
        elif (HERE / name).read_bytes() != content.encode():
            raise SystemExit(f"{name} failed replay")
    print(
        "Retrospective comparisons:",
        summary["sample_galaxies"],
        summary["sample_rings"],
    )
    for name, result in summary["scores"].items():
        print(name, result)
    for width, result in summary["shape"].items():
        print(width, result["infeasible"])
    hits = summary["scores"]["retention"]["coverage_rings_and_complete_curves"][5][0]
    if args.require_coverage and hits != summary["sample_rings"]:
        raise SystemExit(
            "Conditional transition misses selected rings at five quoted errors"
        )


if __name__ == "__main__":
    main()
