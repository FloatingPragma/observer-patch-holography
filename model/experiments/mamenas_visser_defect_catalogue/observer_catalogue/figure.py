"""Plot the catalogue's single-port contrasts and joined three-port phase records."""
from io import BytesIO
import json

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from .__main__ import HERE, RECEIPT
from . import local


def draw(data):
    plt.rcParams.update({"svg.hashsalt": "mamenas-visser-observer-catalogue", "svg.fonttype": "none",
                         "font.size": 10, "axes.spines.top": False, "axes.spines.right": False})
    fig, (left, right) = plt.subplots(1, 2, figsize=(11.7, 4.25), layout="constrained")
    local_data, groups = data["local_survey"], data["joined_survey"]
    decoded = local.read_archives(local_data)
    examples = [(1, "opposite uniform"), (0, "opposite uniform"), (0, "within pure"), (0, "within planar mixture")]
    names = ["Vacancy", "Excess", "Internal, pure", "Internal, mixed"]
    for j, (method, label, color) in enumerate(zip(local.METHODS, ("Port reader", "Seam reader"),
                                                   ("#12645f", "#9e4e27"), strict=True)):
        values, errors = [], []
        for b, recipe in examples:
            lot = next(k for k, s in local_data["source_key"].items() if (s["background"], s["source"]) == (b, recipe))
            reading = decoded[lot][method][-1]
            m = reading["mean_incident_mismatch"]
            values.append(m)
            errors.append([m - reading["incident_interval"][0], reading["incident_interval"][1] - m])
        left.errorbar(values, np.arange(4) + (j - .5) * .18, xerr=np.asarray(errors).T,
                      fmt="o" if j == 0 else "s", ms=5, capsize=3, label=label, color=color)
    left.set(yticks=range(4), yticklabels=names, xlim=(0, .81), ylim=(3.65, -.6),
             xlabel="Mean squared mismatch on the five incident seams")
    left.legend(loc="lower right", frameon=False)
    left.set_title("One-port records after 150 services", loc="left", fontweight="bold", pad=12)
    left.grid(axis="x", alpha=.18)
    for offset, (recipe, field, label, color) in enumerate((
            ("coherent", "fourier_0_1_2_other", "Coherent triple", "#12645f"),
            ("matching classical labels", "fourier_0_1_2_other", "Classical mixture", "#9e4e27"),
            ("coherent", "after_shuffling_one_trial_list", "Shuffled trial IDs", "#66638c"))):
        lot = next(k for k, s in groups["source_key"].items() if s["source"] == recipe and len(s["ports_in_common_chart"]) == 3)
        lab = groups["archives"][lot][0]
        counts = np.asarray(lab["held"][field][:3])
        right.bar(np.arange(3) + (offset - 1) * .23, counts / lab["shots_per_bank"], width=.22, label=label, color=color)
    right.set(xticks=range(3), xlabel="Sum of the three local phase tags, modulo three",
              ylabel="Fraction of all trials", ylim=(0, 1.09))
    right.set_title("Joined readings on three ports", loc="left", fontweight="bold", pad=12)
    right.legend(frameon=False, loc="upper right")
    buf = BytesIO()
    fig.savefig(buf, format="svg", metadata={"Date": None, "Title": "Particle records on the Mamenas-Visser cell"})
    plt.close(fig)
    return buf.getvalue()


if __name__ == "__main__":
    (HERE / "measurements.svg").write_bytes(draw(json.loads(RECEIPT.read_text())))
