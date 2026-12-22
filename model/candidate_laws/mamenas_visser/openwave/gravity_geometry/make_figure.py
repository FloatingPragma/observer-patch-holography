import argparse
import io
import json
import os
import tempfile
from pathlib import Path
import numpy as np
from common import HERE

cli = argparse.ArgumentParser(
    description="Reproduce the clock and overlap-source figure."
)
cli.add_argument(
    "--check", action="store_true", help="Compare the rendering with the saved SVG."
)
args = cli.parse_args()

with tempfile.TemporaryDirectory() as cache:
    os.environ["MPLCONFIGDIR"] = cache
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.ticker import PercentFormatter

    radar = json.loads((HERE / "radar.json").read_text())["runs"]
    overlap = json.loads((HERE / "overlap.json").read_text())["midpoint"]
    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 10,
            "svg.fonttype": "none",
            "svg.hashsalt": "mv-gravity",
        }
    )
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(11.3, 4.4), layout="constrained")
    for reader, color, label in (
        ("booking", "#125d75", "SWAP sign"),
        ("spin", "#ad512e", "Spin click"),
    ):

        def hist(key):
            r = radar[reader + "_" + key]
            return np.array(r["arrival_ticks_then_timeout"][:-1]) / r["trials"]

        held = hist("AC")
        inferred = np.convolve(hist("AB"), hist("BC"))[: len(held)]
        ax.step(
            np.arange(len(held)),
            held.cumsum(),
            where="post",
            color=color,
            lw=2.2,
            label=label + " return",
        )
        ax.plot(
            np.arange(0, len(held), 4),
            inferred.cumsum()[::4],
            "o",
            ms=3.4,
            mfc="white",
            color=color,
            label=label + " prediction",
        )
    ax.set(
        xlim=(-1, 96),
        ylim=(-0.025, 1.045),
        xlabel="Origin clock reading (active local bookings)",
        ylabel="Fraction of all trials returned",
        title="Three-station round trip",
    )
    ax.yaxis.set_major_formatter(PercentFormatter(1))
    ax.legend(loc="lower right", frameon=False, fontsize=9)
    xs = np.arange(len(overlap))
    q = np.array([r["signed_sparse_minus_dense"] for r in overlap]) * 1000
    bounds = np.array([r["signed_99"] for r in overlap]).T * 1000
    bx.axhline(0, c="#626971", lw=1)
    bx.errorbar(
        xs,
        q,
        yerr=np.vstack((q - bounds[0], bounds[1] - q)),
        fmt="o",
        capsize=4,
        color="#673c74",
        lw=1.7,
    )
    bx.set(
        xticks=xs,
        xticklabels=[r["bookings"] for r in overlap],
        xlabel="Total local bookings (matched in both arms)",
        ylabel="Change in connected modular score (millinats)",
        title="Omitting one source interrogation",
        xlim=(-0.5, 3.5),
    )
    for a in (ax, bx):
        a.spines[["top", "right"]].set_visible(False)
        a.grid(axis="y", alpha=0.18)
    target = HERE / "clock-and-source.svg"
    if args.check:
        rendered = io.BytesIO()
        fig.savefig(rendered, format="svg", metadata={"Date": None})
        if rendered.getvalue() != target.read_bytes():
            raise ValueError(f"The rendered figure differs from {target.name}")
        print(f"Verified {target.name}")
    else:
        fig.savefig(target, metadata={"Date": None})
    if os.environ.get("MV_PREVIEW"):
        fig.savefig(Path(os.environ["MV_PREVIEW"]), dpi=125)
    plt.close(fig)
