"""Read position and rest-shell occupancy on the actual homogeneous charged guide."""

import argparse
from hashlib import sha256
import json
import math
from pathlib import Path

import numpy as np
from scipy.stats import beta

from model.candidate_laws.mamenas_visser.openwave.observer_metrology.electron_inertia import (
    __main__ as motion,
    detector as guide,
)

HERE = Path(__file__).resolve().parent
MESH = 64
SITES = MESH * guide.LENGTH
WIDTH = 64
STOPS = (0, 64, 4096)
SHOTS = 2**32
BUDGET = 2048
TAIL = 0.01 / (2 * BUDGET)
SEEDS = (470219, 470237)
CHARTS = ("L13", "independent_charts")
SOURCES = (
    "rest_wave",
    "moving_wave",
    "motion_grating",
    "position_herald",
    "herald_parked",
    "hidden_herald",
)


def interval(hits, returned):
    if not 0 <= hits <= returned or not returned:
        raise ValueError("Invalid conditional detector counts")
    lo = beta.ppf(TAIL, hits, returned - hits + 1) if hits else 0
    hi = beta.isf(TAIL, hits + 1, returned - hits) if hits < returned else 1
    return [math.floor(lo * 1e12) / 1e12, math.ceil(hi * 1e12) / 1e12]


def read(distribution, success, rng):
    probabilities = np.array(distribution)
    if min(probabilities) < -1e-12 or not np.isclose(
        sum(probabilities), 1, atol=1e-12, rtol=0
    ):
        raise ArithmeticError("Incomplete terminal distribution")
    probabilities = probabilities.clip(0, 1)
    counts = rng.multinomial(
        SHOTS, np.r_[success * probabilities / probabilities.sum(), 1 - success]
    )
    n = int(counts[:-1].sum())
    return {
        "counts": counts.tolist(),
        "returned": n,
        "intervals": [interval(int(k), n) for k in counts[:-1]],
    }


def compact_flight(coin, rail, stops=STOPS):
    """All accessible sites after a heralded point launch, via two-tick real-space steps."""
    wave = np.array([rail], dtype=complex)
    snapshots = {}
    for tick in range(0, max(stops) + 1, 2):
        if tick in stops:
            x = -tick + 4 * np.arange(len(wave))
            p = np.sum(abs(wave) ** 2, axis=1)
            if not np.isclose(p.sum(), 1, rtol=0, atol=2e-10):
                raise ArithmeticError("Position-space walk lost norm")
            snapshots[tick] = (x, p / p.sum())
        if tick == max(stops):
            break
        incoming = (coin @ wave.T).T
        pos = (incoming[:, 0] + incoming[:, 1]) / 2
        neg = (incoming[:, 0] - incoming[:, 1]) / 2
        next_wave = np.zeros((len(wave) + 1, 2), complex)
        next_wave[1:] += np.column_stack([pos, pos])
        next_wave[:-1] += np.column_stack([neg, -neg])
        wave = (coin @ next_wave.T).T
    return snapshots


def grating_window(modes, center, tick):
    u, v = (np.linalg.matrix_power(B, tick // 2) @ rail for B, rail in modes)
    dq = 2 * np.pi / SITES
    first = center - WIDTH // 2
    cross = np.vdot(u, v) * np.exp(1j * dq * (first + (WIDTH - 1) / 2))
    return WIDTH / SITES + cross.real * np.sin(WIDTH * dq / 2) / (
        SITES * np.sin(dq / 2)
    )


def shell(gap, relative):
    # Stable near q=0. cos(2e)=cos(2g)cos(2q) on the positive branch.
    e = gap * (1 + relative)
    qlimit = np.arcsin(np.sqrt(np.sin(e + gap) * np.sin(e - gap) / np.cos(2 * gap)))
    last = int(np.floor(SITES * qlimit / (2 * np.pi)))
    count = 2 * (2 * last + 1)
    return {
        "relative_energy_excess": relative,
        "max_winding_from_each_minimum": last,
        "winding_count": count,
        "one_site_probability_upper": count / SITES,
        "effective_sites_lower": SITES / count,
    }


def audit(lab_seed, z):
    coin = np.diag([z, z.conjugate()]) / abs(z)
    _, rail = guide.source_mode(coin, 0, True)
    modes = [guide.source_mode(coin, k * 2 * np.pi / SITES, True) for k in (1, 2)]
    flight = compact_flight(coin, rail)
    rng = np.random.default_rng(lab_seed)
    source_data = {}
    for label in SOURCES:
        records = {}
        prepared_point = label.startswith("position_") or label == "herald_parked"
        centre = int(rng.integers(SITES))
        for tick in STOPS:
            success = min(1.0, abs(z) ** (2 * tick))
            if label == "motion_grating":
                inside = grating_window(modes, centre, tick)
                opposite = grating_window(modes, centre + SITES // 2, tick)
            elif prepared_point:
                if label == "herald_parked":
                    x, p = np.array([0]), np.array([1.0])
                else:
                    x, p = flight[tick]
                inside = float(p[(x >= -WIDTH // 2) & (x < WIDTH // 2)].sum())
                opposite = 0.0
            else:
                inside = opposite = WIDTH / SITES
            pos = read([inside, opposite, 1 - inside - opposite], success, rng)
            rest = (
                2 / SITES
                if prepared_point or label == "hidden_herald"
                else float(label == "rest_wave")
            )
            spectral = read([rest, 1 - rest], success, rng)
            result = {"position": pos, "moving_guide_rest_filter": spectral}
            if label == "rest_wave":
                leakage = spectral["intervals"][1][1]
                result["every_interval_of_64_sites_upper"] = min(
                    1.0, (math.sqrt(WIDTH / SITES) + math.sqrt(leakage)) ** 2
                )
            if prepared_point:
                front = float(p[abs(x) == tick].sum())
                result["ballistic_fronts"] = read([front, 1 - front], success, rng)
                if tick == 0:
                    # Conditional offsets allow exact marginalization over all uniformly random herald positions.
                    result["first_eight_public_herald_addresses"] = rng.integers(
                        SITES, size=8
                    ).tolist()
            records[str(tick)] = result
        source_data[label] = {
            "frame": "offset from public herald"
            if prepared_point
            else "prospective absolute center",
            "prospective_center": None if prepared_point else centre,
            "records": records,
        }
    return source_data


def run():
    charts, clocks, _, roles = motion.inputs()
    if SITES % 4 or MESH != 64:
        raise ValueError("The rest-shell degeneracy requires the enrolled even ring")
    folders = HERE.parents[1]
    paths = {
        "protocol": HERE / "PROTOCOL.md",
        "motion": motion.HERE / "results.json",
        "daughter": motion.ROLES,
        "native_free_release": folders / "row_04/independent_release/records.json",
        "native_clock_material": folders / "row_03/weighed_return/results.json",
        "old_row2": HERE.parent / "results.json",
    }
    out = {
        "schema": "mv.ow02.charged-localization.v1",
        "sites": SITES,
        "interval_width_sites": WIDTH,
        "chart_circumference": guide.LENGTH,
        "mesh": MESH,
        "terminal_middle_tags": roles,
        "starts_per_bank": SHOTS,
        "all_bin_confidence": 0.99,
        "bin_budget": BUDGET,
        "seeds": SEEDS,
        "charts": {},
        "inputs_sha256": {
            k: sha256(p.read_bytes()).hexdigest() for k, p in paths.items()
        },
        "position_order": ["local window", "antipodal window", "elsewhere", "refused"],
        "momentum_order": [
            "positive-branch k=0 or k=L/2 on moving guide",
            "other",
            "refused",
        ],
    }
    for ix, chart in enumerate(CHARTS):
        z = charts[chart][MESH]["terminal"]
        item = {
            "gap_per_tick": abs(np.angle(z)),
            "shells": [shell(abs(np.angle(z)), d) for d in (0.0, 0.01, 0.25)],
            "labs": [],
        }
        for seed, clock in zip(SEEDS, clocks, strict=True):
            item["labs"].append(
                {
                    "clock_opportunities": {
                        str(t): motion.stop(clock, t) if t else 0 for t in STOPS
                    },
                    "panels": audit(np.random.SeedSequence([seed, ix]), z),
                }
            )
        out["charts"][chart] = item
    n_bins = sum(
        len(bank["intervals"])
        for chart in out["charts"].values()
        for lab in chart["labs"]
        for panel in lab["panels"].values()
        for row in panel["records"].values()
        for bank in row.values()
        if isinstance(bank, dict) and "intervals" in bank
    )
    if n_bins > BUDGET:
        raise ArithmeticError("Simultaneous bin budget exceeded")
    out["interval_count"] = n_bins
    return out


def main():
    p = argparse.ArgumentParser(description=__doc__)
    mode = p.add_mutually_exclusive_group(required=True)
    mode.add_argument("--check", action="store_true")
    mode.add_argument("--write", action="store_true")
    args = p.parse_args()
    data = run()
    path = HERE / "results.json"
    payload = json.dumps(motion.clean(data), indent=1, allow_nan=False) + "\n"
    if args.check:
        if path.read_text() != payload:
            raise SystemExit("Spatial/spectral records differ")
    else:
        path.write_text(payload)
    print(
        f"Verified hidden windows, spectral checks and position-herald releases over {SITES:,} sites."
    )


if __name__ == "__main__":
    main()
