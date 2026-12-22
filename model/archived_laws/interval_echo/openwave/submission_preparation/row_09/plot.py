"""Render the signed-current and ordinary-energy comparisons in this packet."""

import json
from pathlib import Path

import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
SOURCE = HERE / "snapshot/model/candidate_laws/interval_echo/openwave"


def read(filename):
    return json.loads((SOURCE / filename).read_bytes())


def main():
    current = read("row_09_neutral/critical_emission/charge_current/results.json")
    short = read("row_20_electric/guard_echo/short/results.json")["panels"]["1"]
    figure, (signs, energy) = plt.subplots(
        1, 2, figsize=(9.3, 3.7), layout="constrained"
    )
    for study, marker in zip(current["settings"], ("o", "s"), strict=True):
        points = [study["native_standards"][q]["Y"][0] for q in ("-2", "0", "2")]
        signs.plot(
            [-2, 0, 2],
            points,
            marker=marker,
            label=f"{study['dwell_in_pi_units']}π dwell",
            lw=1,
        )
    signs.set(
        xticks=[-2, 0, 2],
        xlim=(-2.35, 2.35),
        ylim=(-0.05, 1.05),
        xlabel="Signed transfer into the aperture",
        ylabel="Quadrature probe return probability",
        title="Signed-source calibration",
    )
    signs.legend(frameon=False)
    runs = short["finite_guide_records"]
    energy.bar(
        ["23 dimers", "45 dimers"],
        [
            runs[n]["ordinary_energy"]["ordinary_one_mode_minus_vacuum"]
            for n in ("23", "45")
        ],
        color="#147d73",
        width=0.5,
    )
    cutoff = runs["23"]["ordinary_energy"]["ordinary_light_cutoff"]
    energy.axhline(
        cutoff, color="#bd602c", linestyle="--", label="One tenth of the parent gap"
    )
    energy.set(
        ylabel="Energy above the matched cold mode",
        ylim=(0, cutoff * 1.24),
        title="Short native pulse calendar",
    )
    energy.legend(frameon=False, loc="upper right")
    for ax in (signs, energy):
        ax.spines[["right", "top"]].set_visible(False)
        ax.grid(axis="y", alpha=0.15)
    figure.savefig(HERE / "observer_records.png", dpi=175)
    plt.close(figure)


if __name__ == "__main__":
    main()
