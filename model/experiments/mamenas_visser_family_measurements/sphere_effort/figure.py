"""Plot the measured coincidence rate at each number of active local repairs."""

import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
from matplotlib import pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent


def main():
    data = json.loads((HERE / "results.json").read_text())
    figure, axis = plt.subplots(figsize=(7.5, 4.2), layout="constrained")
    for label, title, colour, marker in (
        ("vacancy", "Isolated vacancy", "#176665", "o"),
        ("excess", "Isolated mark", "#855212", "s"),
    ):
        records = data["observer_counts"]["13"][label]["by_active_count"]
        rates = 100 * np.array([r["both_fraction"] for r in records])
        band = 100 * np.array([r["joint_99pct"] for r in records])
        predicted = 100 * np.array(
            data["computed_probabilities"][label]["both_by_active_count"]
        )
        x = np.arange(len(records))
        axis.plot(x, predicted, color=colour, linewidth=1.6)
        axis.errorbar(
            x,
            rates,
            yerr=[rates - band[:, 0], band[:, 1] - rates],
            color=colour,
            fmt=marker,
            fillstyle="none",
            markeredgewidth=1.5,
            capsize=3,
            label=title,
        )
    axis.set(
        xlabel="Active internal bookings at the minority port (out of five)",
        ylabel="Both readers clicked (%)",
        xticks=range(6),
        ylim=(-2, 76),
    )
    axis.spines[["top", "right"]].set_visible(False)
    axis.grid(axis="y", color="#cbd7d5", linewidth=0.6)
    axis.legend(frameon=False, loc="upper left")
    figure.savefig(HERE / "coincidences.png", dpi=180)
    plt.close(figure)


if __name__ == "__main__":
    main()
