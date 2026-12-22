"""Propagate published SWAP booking counts through the two calibrated source gaps."""

import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.optimize import brentq
from scipy.stats import beta, binom

from model.executable_model import rotations
from model.experiments.mamenas_visser_family_measurements.electron_prediction.cyclic_service import (
    __main__ as family,
    detectors as source,
)
from .. import __main__ as motion


HERE = Path(__file__).resolve().parent
N = source.STOCK
MESH = 64
S = np.sqrt(2) / MESH
PAIR = source.mv.port_vectors()[0][list(source.EDGE)]
K = source.mv.THETA * np.linalg.norm(PAIR.sum(axis=0)) / 8
SEEDS = (807487, 807491)
REPEATS = 4096
ALPHA = 0.01
ELECTRON = 0.51099895069
CASES = {
    "uniform_on_L12": ("independent_charts", "L12"),
    "uniform_on_uniform": ("independent_charts", "independent_charts"),
    "L13_on_L12": ("L13", "L12"),
}


def angle(contrast):
    return K * contrast * np.sqrt(4 + contrast**2)


def weight(phase, tag):
    return (1 / np.sqrt(2) + np.cos(phase + 2 * np.pi * tag / 3)) ** 2 / 3


def gap(p, a):
    return np.arctan2(p * np.sin(a), 1 - p * (1 - np.cos(a)))


def booked_angle(clicks):
    return angle(2 * np.sqrt(np.asarray(clicks) / N))


def count_bounds(s, slots):
    tail = ALPHA / (2 * slots)
    probability = s * s / 4
    lo, hi = (int(binom.ppf(q, N, probability)) for q in [tail, 1 - tail])
    if (
        binom.cdf(lo - 1, N, probability) > tail + 1e-10
        or binom.sf(hi, N, probability) > tail + 1e-10
    ):
        raise ArithmeticError("The binomial interval missed its tail budget")
    return [lo, hi]


def ratio_bounds(pe, pm, service, shared):
    """Valid over all triples in the booking box, retaining a shared service."""
    lo, hi = service
    if not (
        0 < lo <= hi < np.pi / 4 and 0 < min(pe) <= max(pe) < min(pm) and max(pm) < 1
    ):
        raise ValueError(
            "Gap monotonicity or small-angle range incompatible with this preparation"
        )
    if not shared:
        return gap(pe[0], lo) / gap(pm[1], hi), gap(pe[1], hi) / gap(pm[0], lo)
    u = 1 - np.cos(service)

    def tangent(p):
        return p * np.sin(hi) / (1 - p * u[1])

    # atan(t)/t lies between 1-t²/3 and 1 for positive t here.
    lower = (
        pe[0]
        / pm[1]
        * (1 - pm[1] * u[1])
        / (1 - pe[0] * u[0])
        * (1 - tangent(pe[1]) ** 2 / 3)
    )
    upper = (
        pe[1]
        / pm[0]
        * (1 - pm[0] * u[0])
        / (1 - pe[1] * u[1])
        / (1 - tangent(pm[1]) ** 2 / 3)
    )
    return lower, upper


def mc_interval(hits, total):
    tail = ALPHA / (2 * len(CASES) * 2)
    return [
        float(beta.ppf(tail, hits, total - hits + 1)) if hits else 0.0,
        float(beta.isf(tail, hits + 1, total - hits)) if hits < total else 1.0,
    ]


def source_check(charts, roles, receipt):
    for chart, modes in charts.items():
        theta = booked_angle(
            receipt["runs"][chart]["selector_stock"]["minus_aa_bb_ab"][2]
        )
        for mesh, pair in modes.items():
            service = booked_angle(
                receipt["stock_bookings"][str(mesh)]["minus_aa_bb_ab"][2]
            )
            for key, tag in zip(("terminal", "middle"), roles, strict=True):
                z = 1 + weight(theta, tag) * np.expm1(-1j * service)
                np.testing.assert_allclose(z, pair[key], atol=2e-14, rtol=0)


def orientation_scan(census, terminal, middle, target, mu):
    counts = np.asarray(census["counts"])
    total = int(sum(counts))
    records = []
    for perm in rotations():
        tip, a, b = perm[5], perm[0], perm[1]
        first, second = counts[tip] / total, (counts[a] + counts[b]) / total
        phi = first + second - 2 * first * second
        ratio = gap(weight(target, terminal), angle(S)) / gap(
            weight(phi, middle), angle(S)
        )
        records.append(
            {
                "tip": tip,
                "seam": [a, b],
                "muon_selector_phase": phi,
                "mass_MeV_c2": mu * ratio,
            }
        )
    m = np.array([row["mass_MeV_c2"] for row in records])
    return {
        "L12_counts": counts.tolist(),
        "total": total,
        "records": records,
        "range": [min(m), max(m)],
        "orientations_below_electron": int(np.sum(m < ELECTRON)),
        "orientations_above_electron": int(np.sum(m > ELECTRON)),
    }


def run():
    charts, _, standard, roles = motion.inputs()
    terminal, middle = roles
    if tuple(roles) != (1, 2):
        raise ValueError("The monotone selectors apply to the enrolled daughter roles")
    history = json.loads((family.HERE / "results.json").read_bytes())
    weighing = json.loads((HERE.parent / "results.json").read_bytes())
    geometry = source.sphere_sources(json.loads(family.CENSUS.read_bytes()))
    nominal = {chart: data["phase"] for chart, data in geometry.items()}
    source_check(charts, roles, history)
    stocks = {
        chart: brentq(lambda s: angle(s) - p, 0, np.sqrt(2))
        for chart, p in nominal.items()
    }
    bookings = {
        "service": S,
        "separate_service": S,
        **stocks,
        "other_L12": stocks["L12"],
        "other_independent_charts": stocks["independent_charts"],
    }
    limits = {name: count_bounds(s, len(bookings)) for name, s in bookings.items()}
    theta_bounds = {k: booked_angle(v) for k, v in limits.items()}
    if any(
        not (0.20 <= theta_bounds[k][0] < theta_bounds[k][1] <= 0.24) for k in stocks
    ):
        raise ArithmeticError("A selector left its monotone branch")
    mu, u_mu = standard["middle_role_mass_MeV_c2"], standard["standard_uncertainty"]
    samples = []
    for seed in SEEDS:
        rng = np.random.default_rng(seed)
        samples.append(
            {
                name: rng.binomial(N, s * s / 4, size=REPEATS)
                for name, s in bookings.items()
            }
        )
    results = {}
    for label, (target, anchor) in CASES.items():
        pe, pm = weight(nominal[target], terminal), weight(nominal[anchor], middle)
        booked = (
            mu
            * np.angle(charts[target][MESH]["terminal"])
            / np.angle(charts[anchor][MESH]["middle"])
        )
        light_source, standard_source = (
            f"{target}/{MESH}/terminal",
            f"{anchor}/{MESH}/middle",
        )
        record = {
            "infinite_stock_mesh64": mu * gap(pe, angle(S)) / gap(pm, angle(S)),
            "refined_both_infinite_stock": mu * pe / pm,
            "refined_target_mesh64_anchor": mu
            * pe
            * (2 * np.sqrt(2) * K)
            / (MESH * gap(pm, angle(S))),
            "original_booked_model_gap": booked,
            "original_motion_counts_MeV_c2": {},
            "rebooked": {},
        }
        for lab, panel in weighing["motion"].items():
            t = panel[light_source]["current"]["selected"]
            a = panel[standard_source]["current"]["selected"]
            unit = motion.units(t, a, standard)
            if (
                not unit["with_one_anchor_uncertainty"][0]
                <= booked
                <= unit["with_one_anchor_uncertainty"][1]
            ):
                raise ArithmeticError(
                    "Analytic gap was not recovered by the original motion detector"
                )
            record["original_motion_counts_MeV_c2"][lab] = unit
        for shared in (True, False):
            m_service = "service" if shared else "separate_service"
            m_selector = anchor if shared else "other_" + anchor
            values = []
            tails = []
            for sample in samples:
                e = gap(
                    weight(booked_angle(sample[target]), terminal),
                    booked_angle(sample["service"]),
                )
                m = gap(
                    weight(booked_angle(sample[m_selector]), middle),
                    booked_angle(sample[m_service]),
                )
                converted = mu * e / m
                values.append(converted)
                tails.append(int(np.count_nonzero(converted >= ELECTRON)))
            mix = np.concatenate(values)
            pl = np.sort(weight(theta_bounds[target], terminal))
            pm_ = np.sort(weight(theta_bounds[m_selector], middle))
            lo, hi = ratio_bounds(pl, pm_, theta_bounds["service"], shared)
            record["rebooked"][
                "shared_service" if shared else "separate_preparations"
            ] = {
                "model_gap_interval_99": [lo * mu, hi * mu],
                "with_one_muon_uncertainty": [lo * (mu - u_mu), hi * (mu + u_mu)],
                "pooled_empirical_005_median_995": np.quantile(
                    mix, [0.005, 0.5, 0.995]
                ).tolist(),
                "pooled_sd": float(np.std(mix, ddof=1)),
                "above_reference_per_lab": tails,
                "probability_above_reference_MC_interval_99": mc_interval(
                    sum(tails), len(mix)
                ),
            }
        results[label] = record
    paths = {
        "protocol": HERE / "PROTOCOL.md",
        "motion": HERE.parent / "results.json",
        "source": family.HERE / "results.json",
        "sphere_census": family.CENSUS,
        "roles": motion.ROLES,
    }
    raw = {
        "seeds": SEEDS,
        "starts_per_stock": N,
        "minus_AB_by_lab": [{k: v.tolist() for k, v in s.items()} for s in samples],
        "AA_BB_minus_counts": [0, 0],
    }
    encoded = json.dumps(raw, separators=(",", ":")).encode()
    output = {
        "schema": "mv.electron.booking-repeatability.v1",
        "mesh": MESH,
        "terminal_middle_tags": roles,
        "muon_standard": standard,
        "external_electron_MeV_c2": ELECTRON,
        "seeds": SEEDS,
        "replicates_per_lab": REPEATS,
        "all_stock_draws_per_replication": len(bookings),
        "nominal_selector_phases": nominal,
        "stock_contrasts": bookings,
        "simultaneous_count_bounds": limits,
        "cases": results,
        "level12_anchor_orientation": orientation_scan(
            geometry["L12"], terminal, middle, nominal["independent_charts"], mu
        ),
        "uncompressed_counts_sha256": sha256(encoded).hexdigest(),
        "inputs_sha256": {
            k: sha256(p.read_bytes()).hexdigest() for k, p in paths.items()
        },
    }
    return output, encoded


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--check", action="store_true")
    mode.add_argument("--write", action="store_true")
    options = parser.parse_args()
    result, raw = run()
    payload = json.dumps(motion.clean(result), indent=2, allow_nan=False) + "\n"
    out, counts = HERE / "results.json", HERE / "counts.json.gz"
    if options.check:
        if out.read_text() != payload or gzip.decompress(counts.read_bytes()) != raw:
            raise SystemExit("Fresh-stock packet differs from the stored receipt")
    else:
        counts.write_bytes(gzip.compress(raw, mtime=0))
        out.write_text(payload)
    print(
        f"Verified {len(CASES)} chart transfers, 60 anchor orientations and {2 * REPEATS} fresh bookings."
    )


if __name__ == "__main__":
    main()
