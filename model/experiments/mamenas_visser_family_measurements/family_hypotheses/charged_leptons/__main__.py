"""Read charged daughters, neutral heat and work at the same accepted clock exposure."""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

from model.experiments.mamenas_visser_family_measurements.electron_prediction.cyclic_service import (
    __main__ as cyclic,
    detectors as source,
)
from . import detector as d

HERE = Path(__file__).resolve().parent
PRIOR = cyclic.HERE / "results.json"
SEEDS = (384301, 384302)
PILOTS = 2**28


def fingerprint(file):
    return hashlib.sha256(file.read_bytes()).hexdigest()


def source_words(prior):
    census = json.loads(cyclic.CENSUS.read_bytes())
    if prior["census_sha256"] != fingerprint(cyclic.CENSUS):
        raise ValueError("source census differs")
    geometry = source.sphere_sources(census)
    build = np.random.default_rng(cyclic.SEED)
    stocks = {n: source.book(np.sqrt(2.0) / n, build) for n in cyclic.MESHES}
    service = source.gate(stocks[d.MESH]["contrast"])
    out = {}
    for key in ("L12", "L13"):
        amplitudes, sel = source.selector(geometry[key]["phase"], build)
        expected = prior["runs"][key]
        if sel["minus_aa_bb_ab"] != expected["selector_stock"]["minus_aa_bb_ab"]:
            raise ValueError("selector booking differs")
        z = source.returns(amplitudes, service)
        compiled = np.asarray(
            expected["meshes"][str(d.MESH)]["ideal_return_eigenvalues_re_im"]
        )
        np.testing.assert_allclose(
            z, compiled[:, 0] + 1j * compiled[:, 1], rtol=0, atol=2e-11
        )
        out[key] = z
    out["L13_direct"] = source.returns(amplitudes, service, routed=False)
    return out


def station_calibration(z, omega, rng, bits):
    standing = [
        cyclic.unwrapped(
            [cyclic.interfere(1, zz ** (d.MESH * t), rng) for t in cyclic.TIMES]
        )
        for zz in z
    ]
    order = sorted(range(3), key=lambda i: standing[i]["value"])
    separated = all(
        standing[i]["interval"][1] < standing[j]["interval"][0]
        for i, j in zip(order[:-1], order[1:], strict=True)
    )
    probs = (1.0 + np.sin(omega)) / 2.0
    counts = rng.binomial(PILOTS, probs.round(13))
    radius = np.sqrt(2 * np.log(2 * d.COMPARISONS / d.ALPHA) / PILOTS)
    means = 2 * counts / PILOTS - 1
    intervals = np.arcsin(
        np.clip(np.column_stack([means - radius, means + radius]), -1, 1)
    )
    if not np.all((intervals[:, 0] <= omega) & (omega <= intervals[:, 1])):
        raise ArithmeticError(
            "the independently measured mode ladder missed a booked line"
        )
    work_levels = np.array([-0.125, 0.0, 0.125, 0.5])
    pointer = rng.binomial(PILOTS, (1 + np.sin(d.DELAY * work_levels)) / 2)
    if np.max(abs(2 * pointer / PILOTS - 1 - np.sin(d.DELAY * work_levels))) > radius:
        raise ArithmeticError("battery Ramsey calibration failed")
    clock = {}
    for t in d.CUTS:
        cycles, remaining = divmod(d.MESH * t - 1, sum(bits))
        clock[str(t)] = (
            cycles * len(bits)
            + int(np.flatnonzero(np.cumsum(bits) == remaining + 1)[0])
            + 1
        )
    return {
        "standing": standing,
        "order": order if separated else None,
        "neutral_Y_positive": counts.tolist(),
        "pilot_shots": PILOTS,
        "neutral_angular_intervals": intervals.tolist(),
        "work_pilot_energies": work_levels.tolist(),
        "work_Y_positive": pointer.tolist(),
        "accepted_clock_opportunities": clock,
    }


def coarse(panel, omega):
    pieces = [
        panel.kept[:, omega == 0, :].sum(axis=1),
        panel.kept[:, (omega > 0) & (omega < d.RESOLUTION), :].sum(axis=1),
        panel.kept[:, omega >= d.RESOLUTION, :].sum(axis=1),
    ]
    return np.column_stack(
        [np.stack(pieces).reshape(9, 3).T, panel.refused.sum(axis=(0, 1))]
    )


def long_neutral_pilot(lab, omega, pairs, rng):
    short = np.array(lab["neutral_angular_intervals"])[1:]
    quadratures = np.column_stack([np.cos(8 * omega[1:]), np.sin(8 * omega[1:])])
    hits = rng.binomial(PILOTS, np.clip((1 + quadratures) / 2, 0, 1).round(13))
    x, y = (2 * hits / PILOTS - 1).T
    phase = np.arctan2(y, x)
    radius = np.sqrt(2 * np.log(2 * d.COMPARISONS / d.ALPHA) / PILOTS)
    error = np.arcsin(np.sqrt(2) * radius / np.hypot(x, y))
    first = np.ceil((8 * short[:, 0] - phase - error) / (2 * np.pi))
    last = np.floor((8 * short[:, 1] - phase + error) / (2 * np.pi))
    if np.any(first != last):
        raise ArithmeticError("the eight-unit neutral pilot has no unique winding")
    unwrapped = (phase + 2 * np.pi * first) / 8
    resolved = np.column_stack(
        [
            np.maximum(short[:, 0], unwrapped - error / 8),
            np.minimum(short[:, 1], unwrapped + error / 8),
        ]
    )
    if np.any(resolved[:, 0] > resolved[:, 1]):
        raise ArithmeticError("incompatible neutral clocks")
    levels = np.array([p["interval"] for p in lab["standing"]])

    def comparisons(lines):
        rows = []
        for i, j, _ in pairs:
            low, high = levels[i, 0] - levels[j, 1], levels[i, 1] - levels[j, 0]
            rows.append(np.maximum(lines[:, 0] - high, low - lines[:, 1]))
        return np.array(rows)

    short_sep = comparisons(short)
    long_sep = comparisons(resolved)
    return {
        "delay": 8,
        "XY_positive": hits.tolist(),
        "windings": first.astype(int).tolist(),
        "short_and_long_neutral_intervals": resolved.tolist(),
        "short_grid_overlap_pair_and_zero_based_mode": np.argwhere(
            short_sep[:, : source.SIZE] <= 0
        ).tolist(),
        "long_grid_overlap_pair_and_zero_based_mode": np.argwhere(
            long_sep[:, : source.SIZE] <= 0
        ).tolist(),
        "minimum_measured_grid_separation": float(np.min(long_sep[:, : source.SIZE])),
        "matched_beat_overlap": [
            bool(long_sep[a, source.SIZE + a] <= 0) for a in range(len(pairs))
        ],
    }


def run():
    prior = json.loads(PRIOR.read_bytes())
    clocks = cyclic.appointments()
    if clocks != prior["clock_words"]:
        raise ValueError("the two replayed accepted clock histories differ")
    rngs = [np.random.default_rng(s) for s in SEEDS]
    pilot_rngs = [np.random.default_rng(s) for s in (384811, 384812)]
    readings = {}
    for key, z in source_words(prior).items():
        base, gaps = d.mode_menu(z, source.OMEGA, False)
        ext, _ = d.mode_menu(z, source.OMEGA, True)
        labs = [
            station_calibration(z, ext, rng, bits)
            for rng, bits in zip(rngs, clocks, strict=True)
        ]
        for lab in labs:
            lab["arms"] = {}
        cold = d.cold_starts()

        def record(name, panels, omega, starts, hot=None, meter=True):
            for lab, rng in zip(labs, rngs, strict=True):
                cuts = {}
                for t, panel in panels.items():
                    rows = d.terminal_records(panel, z, omega, starts, rng, meter)
                    order = lab["order"]
                    decisions = (
                        d.inspect(rows, order, hot)
                        if order is not None
                        else {"refused": "unresolved charged order"}
                    )
                    cuts[str(t)] = {"terminal_records": rows, "readings": decisions}
                lab["arms"][name] = cuts

        p, grid_info = d.passive(z, base, cold)
        record("cold_passive_grid", p, base, cold)
        hot = {(j, len(base) + b): i for b, (i, j, _) in enumerate(gaps)}
        starts = cold + list(hot)
        p, matched_info = d.passive(z, ext, starts)
        record("passive_matched", p, ext, starts, hot)
        rectangular = d.driven(z, base, d.CUTS)
        record("cold_switched_grid", rectangular, base, cold)
        record("cold_switched_grid_inert_pointer", rectangular, base, cold, meter=False)
        baseline = source.bath(z, d.MESH)
        errors = {
            str(t): float(np.max(abs(coarse(panel, base) - baseline[t])))
            for t, panel in rectangular.items()
        }
        if max(errors.values()) > 2.0e-9:
            raise ArithmeticError(
                "the metered switched instrument changed its daughter marginals"
            )
        if key != "L13_direct":
            for lab, rng in zip(labs, pilot_rngs, strict=True):
                lab["long_neutral_pilot"] = long_neutral_pilot(lab, ext, gaps, rng)
            record("cold_switched_matched", d.driven(z, ext, d.CUTS), ext, cold)
            smooth = {t: d.driven(z, base, (t,), smooth=True)[t] for t in d.CUTS}
            record("cold_smooth_grid", smooth, base, cold)
        readings[key] = {
            "charged_chart_energies": d.energies(z).tolist(),
            "neutral_menu_including_vacuum": ext.tolist(),
            "beat_pair_parent_daughter": [[i, j] for i, j, _ in gaps],
            "grid_only_nearest_detuning": min(
                (min(abs(g - base[1:])) for _, _, g in gaps), default=None
            ),
            "grid_conservation": grid_info,
            "extended_conservation": matched_info,
            "inherited_daughter_marginal_max_discrepancy": errors,
            "stations": labs,
        }
    return {
        "schema": "oph.mv.charged.family.metered_energy.v1",
        "protocol_sha256": fingerprint(HERE / "PROTOCOL.md"),
        "followup_pilot_protocol_sha256": fingerprint(HERE / "PILOT_PROTOCOL.md"),
        "cyclic_sha256": fingerprint(PRIOR),
        "census_sha256": fingerprint(cyclic.CENSUS),
        "clock_sha256": hashlib.sha256(
            json.dumps(clocks, separators=(",", ":")).encode()
        ).hexdigest(),
        "mesh": d.MESH,
        "shots_per_input": d.SHOTS,
        "seeds": list(SEEDS),
        "joint_probability_intervals": "simultaneous Hoeffding; zero upper bound is one-sided exact binomial",
        "simultaneous_zero_upper": -np.expm1(np.log(d.ALPHA / d.COMPARISONS) / d.SHOTS),
        "battery_initial": d.BATTERY,
        "battery_ramsey_time": d.DELAY,
        "readings": readings,
    }


def clean(obj):
    if isinstance(obj, dict):
        return {k: clean(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [clean(v) for v in obj]
    if isinstance(obj, (np.floating, float)):
        return round(float(obj), 11)
    return obj


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    result = json.dumps(clean(run()), separators=(",", ":"), allow_nan=False) + "\n"
    dest = HERE / "results.json"
    if args.check:
        if dest.read_text() != result:
            raise SystemExit("The charged heat/work records differ.")
        print("All charged heat/work records reproduced.")
    else:
        dest.write_text(result)
        print(dest)


if __name__ == "__main__":
    main()
