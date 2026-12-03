"""Compare rest-gap and inertia assignments on the same charged-cluster guide."""

import argparse
from hashlib import sha256
from itertools import combinations, product
import json
from math import cos, log, pi, sqrt
from pathlib import Path

import numpy as np
from scipy.sparse import coo_matrix, diags
from scipy.sparse.linalg import eigsh

from .composite_inertia import (
    LEPTONS,
    RESULT as MOMENTUM_RECORDS,
    guide_operator,
    lowest,
)

OUT = Path(__file__).with_name("mass-assignment.json")
MIXED_RECORDS = Path(__file__).with_name("mixed_cluster_spectra.json")
REPLICAS = 1 << 27
SEED = 2026120302
METHODS = ("creation_gap", "inertia", "binding_energy", "geometric_mean")


def zero_momentum_meter(ports, stocks, singlet):
    """Apply one observed bond comparison to the stationary preparation."""
    operator, states, orbits = guide_operator(ports, stocks, singlet)
    rows, columns, entries = [], [], []
    invariant_orbits = [path for path, sign in orbits if sign == 1]
    for col, orbit in enumerate(invariant_orbits):
        for row, sign in orbit:
            rows.append(row)
            columns.append(col)
            entries.append(sign / sqrt(len(orbit)))
    translator = coo_matrix(
        (entries, (rows, columns)), shape=(len(states), len(invariant_orbits))
    ).tocsr()
    reduced = translator.T @ operator @ translator
    if reduced.shape[0] <= 12:
        energy, vector = np.linalg.eigh(reduced.toarray())
    else:
        energy, vector = eigsh(
            reduced, k=1, which="SA", v0=np.ones(reduced.shape[0]), tol=1e-12
        )
    wave = translator @ vector[:, 0]
    assert np.linalg.norm(operator @ wave - energy[0] * wave) < 1e-9

    index = {state: i for i, state in enumerate(states)}
    contrast = np.empty(len(states), dtype=bool)
    swapped = np.empty_like(wave)
    for i, state in enumerate(states):
        has_zero, has_one = 0 in state, 1 in state
        contrast[i] = has_zero != has_one
        if contrast[i]:
            target = tuple(sorted(1 - x if x < 2 else x for x in state))
            swapped[i] = wave[index[target]]
        else:
            swapped[i] = -wave[i] if singlet and has_zero else wave[i]
    odds_even = np.square((wave + swapped) / 2)
    odds_odd = np.square((wave - swapped) / 2)
    probs = np.array(
        [
            odds[contrast == d].sum()
            for d in (False, True)
            for odds in (odds_even, odds_odd)
        ]
    )
    assert abs(sum(probs) - 1) < 1e-12
    assert abs(ports * (probs @ [0, 1, 8, 9]) - energy[0]) < 1e-9
    return float(energy[0]), probs / sum(probs)


def held_out(ports, gap, radius, momentum, precision):
    shifts = {
        j: sum(momentum[str(k)]["ramsey_fit"] for k in (-j, j)) / 2 for j in (1, 2)
    }
    lattice_ratio = 4 * cos(pi / ports) ** 2

    def shell_shift(ground, first, ratio):
        squared = ratio * first * (2 * ground + first)
        return squared / (sqrt(ground**2 + squared) + ground)

    intervals = {}
    for name, ratio in (
        ("continuum_relativistic", 4),
        ("lattice_relativistic", lattice_ratio),
    ):
        endpoints = [
            shell_shift(ground, first, ratio)
            for ground, first in product(
                [gap - radius, gap + radius],
                [shifts[1] - precision, shifts[1] + precision],
            )
        ]
        intervals[name] = [min(endpoints), max(endpoints)]
    intervals["cosine_band"] = [
        (shifts[1] - precision) * lattice_ratio,
        (shifts[1] + precision) * lattice_ratio,
    ]
    measured = [shifts[2] - precision, shifts[2] + precision]
    return {
        "training_first_shift": shifts[1],
        "held_out_second_shift": measured,
        "predicted_second_shift": intervals,
        "matches": {
            k: interval[0] <= measured[1] and interval[1] >= measured[0]
            for k, interval in intervals.items()
        },
    }


def proxies(gap, inertia, single_gap, stocks):
    return {
        "creation_gap": gap,
        "inertia": inertia,
        "binding_energy": max(0.0, stocks * single_gap - gap),
        "geometric_mean": sqrt(gap * inertia),
    }


def assignments(rows):
    output = []
    electron, muon, tau = LEPTONS
    for anchor in rows[:3]:
        for method in METHODS:
            value = anchor["proxies"][method]
            if value <= 0:
                output.append(
                    {"anchor": anchor["sector"], "rule": method, "scalable": False}
                )
                continue
            mapped = {
                r["sector"]: electron * r["proxies"][method] / value for r in rows
            }
            candidates = sorted(
                (m, label) for label, m in mapped.items() if m > electron
            )
            # This ranking looks at both target masses and is a descriptive bound, not a forecast.
            ranked = [
                (max(abs(log(m / muon)), abs(log(t / tau))), a, b)
                for (m, a), (t, b) in combinations(candidates, 2)
            ]
            best = min(ranked) if ranked else None
            output.append(
                {
                    "anchor": anchor["sector"],
                    "rule": method,
                    "mapped_MeV_per_c2": mapped,
                    "closest_ordered_pair_after_viewing_benchmarks": (
                        {
                            "muon": best[1],
                            "tau": best[2],
                            "worst_factor": float(np.exp(best[0])),
                        }
                        if best
                        else None
                    ),
                }
            )
    return output


def fitted_power_checks():
    electron, muon, tau = LEPTONS
    symmetric = {1: 1, 2: 34}
    for n in (3, 4, 5):
        symmetric[n] = 34 * symmetric[n - 1] - symmetric[n - 2]
    cases = []
    for anchor, inertia, increments in (
        ("single", 1, [(2, 3), (3, 4)]),
        ("singlet_pair", 32, [(3, 4), (4, 5)]),
        ("triplet_pair", 34, [(3, 4), (4, 5)]),
    ):
        for middle, last in increments:
            power = log(muon / electron) / log(symmetric[middle] / inertia)
            prediction = electron * (symmetric[last] / inertia) ** power
            cases.append(
                {
                    "electron_anchor": anchor,
                    "muon_stocks": middle,
                    "tau_stocks": last,
                    "power_fitted_using_electron_and_muon": power,
                    "predicted_tau_MeV_per_c2": prediction,
                    "fraction_of_benchmark_tau": prediction / tau,
                }
            )
    return cases


def guide_control():
    """Forecast the same inclusive phase readout when guide coefficients change."""
    ports = 30
    control = []
    for n in (1, 2, 3):
        h, states, orbits = guide_operator(ports, n, False)
        boundaries = [2 * sum((k + 1) % ports not in s for k in s) for s in states]
        for contrast, exchange in ((8, 1), (4, 1), (8, 2), (16, 2)):
            changed = exchange * h + diags(
                (contrast - 8 * exchange) * np.array(boundaries)
            )
            gap, first, second = (
                lowest(changed, states, orbits, ports, j)[0] for j in (0, 1, 2)
            )
            step = 2 * pi / ports
            curvature = (32 * (first - gap) - 2 * (second - gap)) / (12 * step**2)
            guide_anisotropy = 1 + 2 * contrast / exchange
            ratio = {1: 1, 2: 2 * guide_anisotropy, 3: 4 * guide_anisotropy**2 - 1}
            exact_inertia = ratio[n] / exchange
            assert abs(1 / curvature / exact_inertia - 1) < 5e-5
            control.append(
                {
                    "stocks": n,
                    "contrast_weight": contrast,
                    "exchange_weight": exchange,
                    "predicted_zero_momentum_bond_cost": round(gap, 10),
                    "predicted_first_relative_phase_per_exposure": round(
                        first - gap, 12
                    ),
                    "predicted_inertia_from_finite_differences": round(
                        1 / curvature, 6
                    ),
                    "analytic_long_guide_inertia": exact_inertia,
                }
            )
    return control


def run():
    raw = MOMENTUM_RECORDS.read_bytes()
    source = json.loads(raw)
    mixed_raw = MIXED_RECORDS.read_bytes()
    mixed = json.loads(mixed_raw)["panels"]
    momentum_precision = source["joint_99_phase_error"] / source["ramsey_exposures"][-1]
    rng = np.random.default_rng(SEED)
    panels = []
    for old in source["panels"]:
        ports, stocks = old["ports"], old["stocks"]
        singlet = old["weak_sector"] == "singlet"
        energy, probs = zero_momentum_meter(ports, stocks, singlet)
        assert abs(energy - old["zero_momentum_energy"]) < 1e-8
        counts = rng.multinomial(REPLICAS, probs)
        gap = float(ports * (counts @ [0, 1, 8, 9]) / REPLICAS)
        radius = (
            9 * ports * sqrt(log(2 * len(source["panels"]) / 0.01) / (2 * REPLICAS))
        )
        assert abs(energy - gap) < radius
        lo, mass, hi = old["finite_inertia_99_low_est_high"]
        name = {
            1: "single",
            2: "triplet_pair",
            3: "symmetric_triple",
            4: "symmetric_quartet",
        }[stocks]
        panels.append(
            {
                "ports": ports,
                "sector": "singlet_pair" if singlet else name,
                "stocks": stocks,
                "single_bond_counts_even_odd_by_contrast": counts.tolist(),
                "zero_momentum_gap": gap,
                "gap_simultaneous_99_interval": [gap - radius, gap + radius],
                "inertia_simultaneous_99_interval_and_estimate": [lo, mass, hi],
                "implied_speed_using_same_layout": sqrt(gap / mass),
                "implied_speed_interval": [
                    sqrt((gap - radius) / hi),
                    sqrt((gap + radius) / lo),
                ],
                "held_out_dispersion": held_out(
                    ports, gap, radius, old["sectors"], momentum_precision
                ),
            }
        )
    summaries = []
    for ports in sorted({p["ports"] for p in panels}):
        board = [p for p in panels if p["ports"] == ports]
        mapped = {p["sector"]: p for p in board}
        triplet, singlet = mapped["triplet_pair"], mapped["singlet_pair"]
        gap_s, gap_t = (p["gap_simultaneous_99_interval"] for p in (singlet, triplet))
        m_s, m_t = (
            p["inertia_simultaneous_99_interval_and_estimate"]
            for p in (singlet, triplet)
        )
        gap_difference = [gap_s[0] - gap_t[1], gap_s[1] - gap_t[0]]
        inertia_difference = [m_s[0] - m_t[2], m_s[2] - m_t[0]]
        assert gap_difference[0] > 0 > inertia_difference[1]
        for row in board:
            row["proxies"] = proxies(
                row["zero_momentum_gap"],
                row["inertia_simultaneous_99_interval_and_estimate"][1],
                mapped["single"]["zero_momentum_gap"],
                row["stocks"],
            )
        mixed_proxies = [
            {
                "sector": f"mixed_{p['stocks']}_{p['mixed_band']}",
                "stocks": p["stocks"],
                "weak_isospin": p["weak_isospin"],
                "hypercharge": p["hypercharge"],
                "proxies": proxies(
                    p["absolute_gap_from_counts"],
                    p["finite_inertia_joint_99_low_central_high"][1],
                    mapped["single"]["zero_momentum_gap"],
                    p["stocks"],
                ),
            }
            for p in mixed
            if p["ports"] == ports and p["minimum_abs_momentum_index"] == 0
        ]
        assert len(mixed_proxies) == 5
        summaries.append(
            {
                "ports": ports,
                "singlet_minus_triplet_gap_interval": gap_difference,
                "singlet_minus_triplet_inertia_interval": inertia_difference,
                "anchors_and_mass_rules": assignments(board),
                "mixed_additions": mixed_proxies,
                "anchors_and_mass_rules_with_mixed": assignments(board + mixed_proxies),
            }
        )
    return {
        "scope": "New simulated random-bond load and swap counts at zero momentum, compared with earlier momentum interferometry on the same uniform guide. The supplied vacant guide fixes zero creation cost. Speed inferences refer to guide lengths per exposure and assume that the guide coordinates calibrate energy and momentum in one common system.",
        "input_momentum_sha256": sha256(raw).hexdigest(),
        "input_mixed_sha256": sha256(mixed_raw).hexdigest(),
        "seed": SEED,
        "replicas_per_stationary_preparation": REPLICAS,
        "joint_gap_and_momentum_coverage_at_least": 0.98,
        "relative_shift_error": momentum_precision,
        "held_out_pass_counts": {
            k: sum(p["held_out_dispersion"]["matches"][k] for p in panels)
            for k in panels[0]["held_out_dispersion"]["matches"]
        },
        "panels": panels,
        "summaries": summaries,
        "e_and_muon_fitted_power_checks": fitted_power_checks(),
        "changed_guide_predictions": guide_control(),
    }


def plot(result, path):
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(figsize=(8.2, 4.9), layout="constrained")
    data = [r for r in result["panels"] if r["ports"] == 30]
    singlet = next(r for r in data if r["sector"] == "singlet_pair")
    symmetric = [r for r in data if r is not singlet]
    new = result["summaries"][-1]["mixed_additions"]
    for key, color, marker, label in (
        ("inertia", "#236c68", "o", "Inertia"),
        ("creation_gap", "#ad4e1d", "s", "Creation energy"),
    ):
        anchor = singlet["proxies"][key]
        ax.plot(
            [r["stocks"] for r in symmetric],
            [r["proxies"][key] / anchor for r in symmetric],
            marker=marker,
            color=color,
            lw=2,
            label=label,
        )
        ax.scatter(
            [r["stocks"] + 0.10 for r in new],
            [r["proxies"][key] / anchor for r in new],
            marker="x",
            color=color,
            s=40,
            zorder=4,
        )
    ax.scatter(2, 1, marker="D", color="#26343e", s=72, zorder=5, edgecolor="white")
    for name, mass in zip(("Electron anchor", "Muon", "Tau"), LEPTONS, strict=True):
        ratio = mass / LEPTONS[0]
        ax.axhline(ratio, color="#637381", ls="--", lw=0.8, zorder=0)
        ax.text(
            4.24,
            ratio,
            name,
            va="center",
            fontsize=9,
            color="#333d45",
            bbox={"facecolor": "white", "edgecolor": "none", "pad": 1.4},
        )
    ax.set(yscale="log", xlim=(0.86, 4.98), ylim=(0.014, 8000), xticks=[1, 2, 3, 4])
    ax.set_xlabel("Number of stocks in the charged cluster")
    ax.set_ylabel("Conditional mass in electron-mass units")
    ax.set_title("Mass assignments diverge on the same guide", loc="left", pad=29)
    ax.text(
        0,
        1.024,
        "30 ports · singlet anchor ◆ · mixed internal bands ×",
        transform=ax.transAxes,
    )
    ax.grid(axis="y", color="#d0d8d8", alpha=0.5, zorder=0)
    ax.legend(loc="upper left", frameon=False)
    fig.savefig(path, dpi=160)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    parser.add_argument("--plot", type=Path)
    args = parser.parse_args()
    result = run()
    if args.verify:
        assert result == json.loads(OUT.read_bytes()), "Stored observer readings differ"
        print("Verified the 15 bond-energy acquisitions and held-out dispersion tests.")
    else:
        print(json.dumps(result, indent=2, allow_nan=False))
    if args.plot:
        plot(result, args.plot)
