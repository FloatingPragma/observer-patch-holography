"""Plot the small certified interval between two commits of observer zero."""
from pathlib import Path
import json
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D


HERE = Path(__file__).resolve().parent


def main():
    runs = json.loads((HERE / "intervals.json").read_text())["runs"]
    example = next(r["four_version_example"] for r in runs if r["level"] == 2)
    events = example["events_owner_version"]
    owners = sorted({o for o, v in events})
    others = [owner for owner in owners if owner != 0]
    middle = len(others)//2
    columns = others[:middle] + [0] + others[middle:]
    x = {owner: i for i, owner in enumerate(columns)}
    fig, ax = plt.subplots(figsize=(7, 4.3), layout="constrained")
    for (a, v), (b, w) in example["covers_parent_child"]:
        home = a == b
        ax.plot([x[a], x[b]], [v, w], color="#164c65" if home else "#c66b33",
                alpha=0.9 if home else .62, lw=1.7 if home else 1.1)
    for owner, version in events:
        ax.scatter(x[owner], version, color="#164c65" if owner == 0 else "#f6f8f9",
                   edgecolor="#164c65", s=45, zorder=3)
    ax.set(xticks=list(x.values()), xticklabels=columns, yticks=range(5), ylim=(-.25,4.4),
           xlabel="Observer address", ylabel="Recorded local version",
           title="One information interval on the Level 2 sphere")
    ax.spines[["right", "top"]].set_visible(False)
    ax.legend(handles=[Line2D([], [], color="#164c65", label="Prior local snapshot"),
                       Line2D([], [], color="#c66b33", label="Supplying peer snapshot")],
              loc="upper left", fontsize=8, frameon=False)
    fig.savefig(HERE / "level2-interval.png", dpi=170)
    plt.close(fig)


if __name__ == "__main__":
    main()
