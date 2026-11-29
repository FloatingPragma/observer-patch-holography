"""Render the clocked ordinary wave numbers and the independently fixed forecasts."""

import json
from math import hypot
from pathlib import Path
from statistics import mean

import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent


def main():
    receipt = json.loads((HERE / "clocked_lines.json").read_bytes())
    fig, (axis, residual, prism) = plt.subplots(
        1, 3, figsize=(13.6, 3.9), layout="constrained"
    )
    forecast = sorted(
        receipt["panels"]["mass_23"]["lines"] + receipt["panels"]["mass_45"]["lines"],
        key=lambda x: mean(x["k"]),
    )
    labels = (
        (
            "native_prediction",
            "exact_native_frequency",
            "Finite lattice",
            "#13786b",
            "-",
        ),
        (
            "native_prediction",
            "parabolic_frequency_tangent",
            "Parabolic tangent",
            "#72668e",
            ":",
        ),
        (
            "unchanged_full_speed_prediction",
            "ordinary_continuum_frequency",
            "Unchanged massless speed",
            "#ba572a",
            "--",
        ),
    )
    for group, key, label, color, style in labels:
        available = [row for row in forecast if group in row]
        axis.plot(
            [mean(row["k"]) for row in available],
            [mean(row[group][key]) for row in available],
            label=label,
            color=color,
            linestyle=style,
        )
    for n, marker, color in ((23, "s", "#482e62"), (45, "o", "#177e83")):
        records = receipt["panels"][f"mass_{n}"]["lines"]
        k = [mean(row["k"]) for row in records]
        w = [mean(row["omega"]) for row in records]
        axis.scatter(k, w, s=13, marker=marker, color=color, label=f"{n} dimers")
        low = [row for row in records if row["k"][1] <= 0.5]
        dx = [mean(row["k"]) for row in low]
        bands = [
            row["unchanged_full_speed_prediction"]["squared_frequency_residual"]
            for row in low
        ]
        mid = [mean(b) * 1e6 for b in bands]
        err = [(b[1] - b[0]) * 0.5e6 for b in bands]
        residual.errorbar(
            dx,
            mid,
            yerr=err,
            fmt=marker,
            ms=4,
            capsize=2,
            color=color,
            label=f"{n} dimers",
        )
    axis.set(
        title="Measured matter waves",
        xlabel="Wave number (rad per dimer)",
        ylabel="Angular frequency (per exchange clock)",
    )
    axis.legend(frameon=False, fontsize=8)
    residual.axhline(0, color="#363636", lw=0.9)
    residual.set(
        title="Unchanged speed on the fixed guide",
        xlabel="Wave number (rad per dimer)",
        ylabel="Measured minus predicted ω² (×10⁻⁶)",
    )
    residual.legend(frameon=False, fontsize=8)
    measured = json.loads((HERE / "prism_lines.json").read_bytes())["cases"]["mass"][
        "lines"
    ]
    ref = json.loads((HERE / "refinement.json").read_bytes())
    k = [mean(r["macro_k"]) for r in measured]
    w = [mean(r["macro_omega"]) for r in measured]
    prism.plot(
        k,
        [mean(r["native_macro_forecast"]) for r in measured],
        color="#13786b",
        label="Finite lattice",
    )
    prism.plot(
        k,
        [
            hypot(ref["reference_mass_exact"], ref["reference_speed_exact"] * q)
            for q in k
        ],
        "--",
        color="#ba572a",
        label="Limiting shell",
    )
    prism.errorbar(
        k,
        w,
        yerr=[(r["macro_omega"][1] - r["macro_omega"][0]) / 2 for r in measured],
        fmt="o",
        ms=4,
        color="#482e62",
        capsize=3,
        label="180-dimer read",
    )
    prism.set(
        title="Four measured prism waves",
        xlabel="Wave number (macro ruler)",
        ylabel="Angular frequency (macro clock)",
    )
    prism.legend(frameon=False, fontsize=8)
    for ax in (axis, residual, prism):
        ax.spines[["right", "top"]].set_visible(False)
        ax.grid(axis="y", alpha=0.15)
    fig.savefig(HERE / "observer_records.png", dpi=175)
    plt.close(fig)


if __name__ == "__main__":
    main()
