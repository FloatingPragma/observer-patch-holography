"""Export the Atlas catalogue and detector sliders from the checked release archive."""

import argparse
import json
from pathlib import Path

import numpy as np

from .depth import digest
from .pack import HERE


def write(path, data):
    path.write_text(json.dumps(data, separators=(",", ":")) + "\n")


def render(archive, destination):
    expected = json.loads((HERE / "receipts/release.json").read_bytes())["files"]
    readings = HERE / "long_13952.json"
    if (
        digest(archive) != expected["long_13952.npz"]
        or digest(readings) != expected[readings.name]
    ):
        raise ValueError("Release archive mismatch")
    src = json.loads(readings.read_bytes())
    keys = ("owners", "arrival", "booked", "panels", "priority")
    triples = [{k: r[k] for k in keys} for r in src["examples"]]
    destination.mkdir(parents=True, exist_ok=True)
    with np.load(archive, allow_pickle=False) as data:
        if (
            set(data.files)
            != set(src["panels"]) | {"examples", "count", "source", "columns"}
            or data["columns"].tolist() != src["columns"]
            or not np.array_equal(data["count"], np.arange(13953))
            or data["source"].item() != src["arrival_sha256"]
            or json.loads(data["examples"].item()) != src["examples"]
        ):
            raise ValueError("Panel list differs from the release")
        for panel in src["panels"]:
            rows = data[panel][:, [2, 4, 5, 7]]
            if rows.shape != (13953, 4) or not np.all(
                (rows >= -1e-10) & (rows <= 1 + 1e-10)
            ):
                raise ValueError("Invalid detector probabilities")
            counts = np.rint(rows * 1000000).astype(int)
            name = "release" if panel == "panel_00" else panel
            write(destination / (name + ".json"), counts.tolist())
    write(destination / "triples.json", triples)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("archive", type=Path)
    p.add_argument("destination", type=Path)
    a = p.parse_args()
    render(a.archive, a.destination)
