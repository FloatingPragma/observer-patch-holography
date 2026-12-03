"""Plot the archived arrival series and repeated material readings on their own axes."""

import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import StrMethodFormatter


HERE = Path(__file__).resolve().parent


def plot():
    arrivals = json.loads((HERE / "heat/history.json").read_text())
    contacts = json.loads((HERE / "scale/results.json").read_text())
    fig, (left, right) = plt.subplots(1, 2, figsize=(10.4, 4.3), layout="constrained")
    colors = {"13": "#244d83", "202": "#b24f22"}
    for level, label, key, marker in [
        ("13", "Level 13", "level13_complete", "o"),
        ("202", "Level 202 interior", "level202_prefix", "s"),
    ]:
        lo, hi, total, _ = np.array(arrivals[key]["binned_series"]).T
        left.plot((lo+hi)/2, total/(hi-lo+1), color=colors[level], lw=2.4, label=label)
        seq = contacts[level]["panel"]["sequence"]
        right.plot([r["accepted_local_contact"] for r in seq],
                   [100*r["nonunit_fraction"] for r in seq], marker=marker,
                   color=colors[level], lw=1.7, markersize=6, label=label)
    # The cutoff is a measured single version, distinct from the last bin mean.
    for label, key, level, offset in [
        ("Last certified\nversion", "level202_prefix", "202", (8, -14)),
        ("Last arrival", "level13_complete", "13", (-61, 16)),
    ]:
        xy = (arrivals[key]["last_exact_version"], arrivals[key]["final_arrivals"])
        left.scatter(*xy, color=colors[level], s=18, zorder=4)
        left.annotate(label, xy, xytext=offset, textcoords="offset points", fontsize=9,
                      color=colors[level])
    left.set(title="Reports reaching one observer", xlabel="Receiver journal version",
             ylabel="New origin reports per version (bin mean)", ylim=(-1100, 46000))
    left.xaxis.set_major_formatter(StrMethodFormatter("{x:,.0f}"))
    left.yaxis.set_major_formatter(StrMethodFormatter("{x:,.0f}"))
    left.legend(frameon=False, fontsize=9, loc="upper right")
    right.set(title="Repeated readings by the same observers", xlabel="Accepted contact in local order",
              ylabel="Observers reading a vacancy or double (%)", xticks=[1,2,3],
              xlim=(.8,3.2), ylim=(19,31))
    right.legend(frameon=False, fontsize=9, loc="upper right")
    for ax in (left, right):
        ax.title.set_fontweight("bold")
        ax.spines[["top","right"]].set_visible(False)
        ax.grid(axis="y", color="#dfe3e5", lw=.7)
        ax.set_axisbelow(True)
    fig.savefig(HERE / "observer-histories.png", dpi=165, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    plot()
