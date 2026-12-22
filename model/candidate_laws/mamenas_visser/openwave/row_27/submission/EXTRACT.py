"""Reduce per-launch records and two ruler banks without carrying any fitted result."""

import argparse
import json
from pathlib import Path

import numpy as np

here = Path(__file__).resolve().parent
gravity = here.parents[1] / "gravity_geometry"
ruler = gravity / "row27_metric/live_ruler"
signal = gravity / "native_signal"


def extract():
    observed = json.loads((ruler / "observations.json").read_bytes())
    timer = json.loads((ruler / "timing.json").read_bytes())
    plan = json.loads((signal / "independent-probe.json").read_bytes())
    with np.load(signal / "independent-probe.npz", allow_pickle=False) as raw:
        events = {}
        for arm in sorted(raw.files):
            table = raw[arm]
            assert table.shape[1] == 4
            events[arm] = [
                np.bincount(table[:, j], minlength=98).tolist() for j in (2, 3)
            ]
    return dict(
        edges=observed["edges"],
        direct=observed["results"]["designated"]["sensors"]["direct"]["counts"],
        ruler_bank=observed["per_bank"],
        stopped=[
            [[a["returns"], a["opportunities"], a["ticks"]] for a in triple]
            for triple in timer["runs"]
        ],
        launcher=plan["launcher"],
        collar=plan["collar"],
        receiver=plan["receiver"],
        horizon=plan["horizon"],
        events=events,
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    dest = here / "inputs.json"
    text = json.dumps(extract(), separators=(",", ":")) + "\n"
    if cli.parse_args().write:
        dest.write_text(text)
    elif dest.read_text() != text:
        raise SystemExit("Extract differs from packet inputs")
