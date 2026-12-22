"""Plot the count of matching reader clicks per native sky aperture."""

import argparse
import json
from pathlib import Path
import sys

import matplotlib

matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.colors import Normalize
import numpy as np


def raster_regions(sim):
    """Locate each displayed ray in the native hierarchy of geodesic triangles."""
    sys.path.insert(0, str(sim.resolve()))
    from oph_model_sim import boards

    lon_edges = np.linspace(-np.pi, np.pi, 721)
    lat_edges = np.linspace(-np.pi / 2, np.pi / 2, 361)
    lam, phi = np.meshgrid(
        (lon_edges[1:] + lon_edges[:-1]) / 2, (lat_edges[1:] + lat_edges[:-1]) / 2
    )
    rays = np.stack(
        (np.cos(phi) * np.cos(lam), np.cos(phi) * np.sin(lam), np.sin(phi)), axis=-1
    ).reshape(-1, 3)
    owner = np.zeros(len(rays), dtype=int)
    rows = np.arange(len(rays))
    for depth in range(4):
        vertices, faces = boards.tower(depth)
        corners = vertices[faces]
        planes = np.cross(corners, corners[:, [1, 2, 0]])
        planes /= np.linalg.norm(planes, axis=2, keepdims=True)
        choices = 20 if depth == 0 else 4
        score = np.empty((len(rays), choices))
        for k in range(choices):
            if depth == 0:
                score[:, k] = (rays @ planes[k].T).min(axis=1)
            else:
                score[:, k] = np.einsum("nij,nj->ni", planes[4 * owner + k], rays).min(
                    axis=1
                )
        child = score.argmax(axis=1)
        if score[rows, child].min() < -5e-13:
            raise ArithmeticError(
                "A displayed direction falls outside its native triangular region"
            )
        owner = child if depth == 0 else 4 * owner + child
    return lon_edges, lat_edges, owner.reshape(lam.shape)


def plot(folder, sim):
    data = json.loads((folder / "patterns.json").read_text())
    sphere = data["levels"]["13"]
    model = data["gateway_address_prediction"]
    actual = 100 * np.asarray(model["observed_region_fraction"])
    prediction = 50 * (
        np.asarray(model["predicted_lower"]) + np.asarray(model["predicted_upper"])
    )
    longitude, latitude, region = raster_regions(sim)
    fig = plt.figure(figsize=(11, 7.1), layout="constrained", facecolor="white")
    grid = fig.add_gridspec(2, 2, height_ratios=(1.08, 1))
    lo = np.floor(min(actual.min(), prediction.min()))
    hi = np.ceil(max(actual.max(), prediction.max()))
    norm = Normalize(lo, hi)
    calibration_title = "Level 13 · from level 12 booking data"
    if model["uncalibrated_endpoints"]:
        calibration_title += " (interval midpoint)"
    sky = []
    for j, (values, title) in enumerate(
        [
            (actual, "Level 13 · observed"),
            (prediction, calibration_title),
        ]
    ):
        ax = fig.add_subplot(grid[0, j], projection="mollweide")
        mesh = ax.pcolormesh(
            longitude,
            latitude,
            values[region],
            cmap="viridis",
            norm=norm,
            shading="flat",
            rasterized=True,
        )
        ax.set_xticks([])
        ax.set_yticks([])
        ax.spines["geo"].set_color("#8e9599")
        ax.set_title(title, fontsize=12, loc="center", pad=6)
        sky.append(ax)
    cb = fig.colorbar(
        mesh, ax=sky, orientation="horizontal", shrink=0.63, aspect=50, pad=0.018
    )
    cb.set_label(
        "Gateway endpoints where both readers clicked after sweep 2 (%)", fontsize=10
    )
    ax = fig.add_subplot(grid[1, 0])
    shape = json.loads((folder / "results.json").read_text())["levels"][-1]
    marginals = [
        shape["internal_meters"][2] / shape["ports"],
        shape["second_sweep"]["internal_meters"][2] / shape["ports"],
    ]
    rate = np.array(sphere["distance_pair_counts"]) / np.array(
        sphere["pair_opportunities"]
    )
    ax.plot(range(4), 100 * rate, "o-", color="#15577c", lw=2.2, label="Observed")
    ax.axhline(
        100 * np.prod(marginals),
        ls="--",
        color="#777",
        lw=1.4,
        label="Product of the two rates",
    )
    ax.set(
        xticks=range(4),
        xlabel="Internal seam distance (0 = same port)",
        ylabel="Coincidence at both cuts (%)",
    )
    ax.set_title("Recurrence by separation", loc="left", fontsize=12)
    ax.set_ylim(bottom=0)
    ax.legend(fontsize=8, frameon=False)
    ax = fig.add_subplot(grid[1, 1])
    response = sphere["gateway_early_to_late"][0]
    x = np.arange(2)
    for k, (color, label, dx) in enumerate(
        [
            ("#8ca6b3", "No earlier neighbor coincidence", -0.18),
            ("#a55328", "Earlier neighbor coincidence", 0.18),
        ]
    ):
        rates = [100 * row[k]["later_both"] / row[k]["eligible"] for row in response]
        ax.bar(x + dx, rates, 0.33, color=color, label=label)
    ax.set_xticks(x, ["Matching sector labels", "Opposite sector labels"], fontsize=9)
    ax.set(ylabel="Later receiver coincidence (%)", ylim=(0, max(28, ax.get_ylim()[1])))
    ax.set_title(
        "Receiver initially had no coincidence · sweep 1", loc="left", fontsize=11
    )
    ax.legend(fontsize=8, frameon=False)
    for axis in fig.axes[-2:]:
        axis.spines[["top", "right"]].set_visible(False)
        axis.grid(axis="y", alpha=0.15)
    fig.suptitle(
        "Agreed polarization readings on the spherical screen",
        fontsize=16,
        fontweight="bold",
    )
    fig.savefig(folder / "RECORD_MAP.png", dpi=170, bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("folder", type=Path)
    ap.add_argument("--sim", type=Path, required=True)
    args = ap.parse_args()
    plot(args.folder, args.sim)
