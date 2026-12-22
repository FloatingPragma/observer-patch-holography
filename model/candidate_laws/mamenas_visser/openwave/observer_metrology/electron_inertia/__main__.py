"""Compare independent motion records of the lightest tagged charged source."""

import argparse
import gzip
import hashlib
import json
from pathlib import Path

import numpy as np

from model.experiments.mamenas_visser_family_measurements.electron_prediction.cyclic_service import (
    __main__ as family,
    detectors as source,
)
from . import comparison, detector as meter, unpolarized

HERE = Path(__file__).resolve().parent
ROLES = HERE.parent / "electron_roles/results.json"
SEEDS = (41473491, 41473493)
METHODS = ("current", "grating")


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def inputs():
    history = json.loads((family.HERE / "results.json").read_bytes())
    roles = json.loads(ROLES.read_bytes())
    orders = {
        tuple(p["compatible_orders"][0])
        for p in roles["panels"]
        if p["arm"] == "matched_return" and len(p["compatible_orders"]) == 1
    }
    if len(orders) != 1 or any(
        len(p["compatible_orders"]) != 1
        for p in roles["panels"]
        if p["arm"] == "matched_return"
    ):
        raise ArithmeticError(
            "The charged source has no unique independent family order"
        )
    light, middle, _ = orders.pop()
    census = family.CENSUS
    if digest(census) != history["census_sha256"]:
        raise ArithmeticError("The sphere census differs from the enrolled source")
    physical = history["physical_inputs"]
    rng = np.random.default_rng(history["seed"])
    stocks = {mesh: source.book(np.sqrt(2) / mesh, rng) for mesh in (32, 64)}
    charts = {}
    for label, geometry in source.sphere_sources(
        json.loads(census.read_bytes())
    ).items():
        amp, selector = source.selector(geometry["phase"], rng)
        if (
            selector["minus_aa_bb_ab"]
            != history["runs"][label]["selector_stock"]["minus_aa_bb_ab"]
        ):
            raise ArithmeticError("The source selector booking did not replay")
        charts[label] = {}
        for mesh, stock in stocks.items():
            if (
                stock["minus_aa_bb_ab"]
                != history["stock_bookings"][str(mesh)]["minus_aa_bb_ab"]
            ):
                raise ArithmeticError("The common seam booking did not replay")
            z = source.returns(amp, source.gate(stock["contrast"]))
            charts[label][mesh] = {"terminal": z[light], "middle": z[middle]}
    clocks = history["clock_words"]
    return charts, clocks, physical, [light, middle]


def reading(scan, mesh, k, method):
    v, bounds, bias = meter.bidirectional(scan[str(k)], method)
    if not 0 < bounds[0] <= bounds[1] < 1:
        raise ArithmeticError("Motion does not resolve a finite positive mass")
    gap, inertia = meter.read_mass(mesh, k, v, method)
    lower = meter.read_mass(mesh, k, bounds[1], method)
    upper = meter.read_mass(mesh, k, bounds[0], method)
    return {
        "winding": k,
        "speed": v,
        "speed_interval": bounds,
        "drift_bias_interval": bias,
        "rest_gap": gap,
        "gap_interval": [lower[0], upper[0]],
        "inertial_curvature_mass": inertia,
        "curvature_mass_interval": [lower[1], upper[1]],
    }


def selected(scan, mesh, method):
    for k in meter.WINDINGS[:-1]:
        _, bounds, _ = meter.bidirectional(scan[str(k)], method)
        if 0.40 <= bounds[0] and bounds[1] <= 0.85:
            return {
                "selected": reading(scan, mesh, k, method),
                "held": reading(scan, mesh, 2 * k, method),
            }
    raise ArithmeticError("The frozen winding menu did not bracket the source")


def units(value, anchor, standard):
    scale = standard["middle_role_mass_MeV_c2"]
    uncertainty = standard["standard_uncertainty"]
    if value is anchor:
        return {
            "MeV_c2": scale,
            "counting_interval": [scale, scale],
            "with_one_anchor_uncertainty": [scale - uncertainty, scale + uncertainty],
        }
    lo, hi = value["gap_interval"]
    a, b = anchor["gap_interval"]
    return {
        "MeV_c2": scale * value["rest_gap"] / anchor["rest_gap"],
        "counting_interval": [scale * lo / b, scale * hi / a],
        "with_one_anchor_uncertainty": [
            (scale - uncertainty) * lo / b,
            (scale + uncertainty) * hi / a,
        ],
    }


def stop(word, n):
    q, r = divmod(n - 1, sum(word))
    return q * len(word) + int(np.flatnonzero(np.cumsum(word) == r + 1)[0]) + 1


def run(charts, clocks, standard, tags):
    labs, summary, checks = {}, {}, {}
    wave_menu = sorted(
        {s * n for k in meter.WINDINGS for n in (k, k + 1) for s in (-1, 1)}
    )
    for lab, seed, word in zip("AB", SEEDS, clocks, strict=True):
        rng = np.random.default_rng(seed)
        pilots = {}
        for mesh in (32, 64):
            pilots[str(mesh)] = {
                str(k): meter.pilot(k, meter.LENGTH * mesh, rng) for k in wave_menu
            }
            if any(p["decoded"] != int(k) for k, p in pilots[str(mesh)].items()):
                raise ArithmeticError(
                    "An independent winding pilot disagrees with the grating"
                )
        data = {
            "ruler": pilots,
            "clock_word": word,
            "grating_stop_opportunities": {
                str(m): stop(word, m * meter.TIME) for m in (32, 64)
            },
            "current_stop_opportunities": stop(word, 2),
            "sources": {},
        }
        results = {}
        controls = {}
        for chart, modes in charts.items():
            for mesh, roles in modes.items():
                for role, z in roles.items():
                    key = f"{chart}/{mesh}/{role}"
                    data["sources"][key] = {
                        str(k): {
                            str(s): meter.run_sign(z, mesh, k, s, rng) for s in (-1, 1)
                        }
                        for k in meter.WINDINGS
                    }
                    results[key] = {
                        method: selected(data["sources"][key], mesh, method)
                        for method in METHODS
                    }
        for name, z, routed in (
            ("free", 1.0, True),
            ("parked", charts["L13"][64]["terminal"], False),
        ):
            bank = {str(s): meter.run_sign(z, 64, 1, s, rng, routed) for s in (-1, 1)}
            data["sources"][name] = {"1": bank}
            controls[name] = {}
            for method in METHODS:
                speed, interval, bias = meter.bidirectional(bank, method)
                expected = float(routed)
                controls[name][method] = {
                    "speed": speed,
                    "interval": interval,
                    "bias_interval": bias,
                }
                if not interval[0] <= expected <= interval[1]:
                    raise ArithmeticError("Reference pulse failed the motion test")
        for modes in results.values():
            for method in METHODS:
                anchor = results["L12/64/middle"][method]["selected"]
                for reading_name, reading_data in modes[method].items():
                    reading_data["physical"] = units(reading_data, anchor, standard)
        labs[lab] = data
        summary[lab] = results
        checks[lab] = controls
    linked = {
        "sphere_census": family.CENSUS,
        "matched_return_receipt": family.HERE / "results.json",
        "daughter_order": ROLES,
        "protocol": HERE / "PROTOCOL.md",
    }
    raw = {
        "shots_per_motion_bank": meter.SHOTS,
        "shots_per_ruler_quadrature": meter.PILOTS,
        "labs": labs,
    }
    report = {
        "schema": "oph.mv.electron_motion.v1",
        "input_sha256": {k: digest(p) for k, p in linked.items()},
        "daughter_selected_terminal_middle_tags": tags,
        "seeds": list(SEEDS),
        "chart_circumference": meter.LENGTH,
        "chart_travel_time": meter.TIME,
        "physical_standard": standard,
        "family_error_probability": 0.01,
        "bank_budget": meter.COMPARISONS,
        "motion": summary,
        "controls": checks,
    }
    return report, raw


def clean(value):
    if isinstance(value, dict):
        return {k: clean(v) for k, v in value.items()}
    if isinstance(value, (tuple, list)):
        return [clean(v) for v in value]
    if isinstance(value, (np.floating, float)):
        return float(f"{value:.12g}")
    return value


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    options = parser.parse_args()
    charts, clocks, standard, tags = inputs()
    report, raw = run(charts, clocks, standard, tags)
    counts = json.dumps(raw, separators=(",", ":"), allow_nan=False).encode()
    report["uncompressed_counts_sha256"] = hashlib.sha256(counts).hexdigest()
    rendered = json.dumps(clean(report), indent=2, allow_nan=False) + "\n"
    output, receipt = HERE / "results.json", HERE / "counts.json.gz"
    if options.check:
        if (
            receipt.exists()
            and gzip.decompress(receipt.read_bytes()) == counts
            and output.read_text() == rendered
        ):
            print(
                "Reproduced terminal-tag motion, winding pilots, muon conversion and both controls."
            )
        else:
            raise SystemExit("Motion weighing receipts differ")
    else:
        receipt.write_bytes(gzip.compress(counts, mtime=0))
        output.write_text(rendered)
    comparison.replay(
        json.loads(output.read_text()), ROLES, digest, clean, options.check
    )
    unpolarized.replay(charts, clocks, standard, options.check, clean, units, stop)


if __name__ == "__main__":
    main()
