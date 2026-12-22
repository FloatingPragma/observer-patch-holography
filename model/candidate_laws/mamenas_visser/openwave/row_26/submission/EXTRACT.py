"""Extract full six-bin detector counts and the addressed native cell for the offline check."""

import argparse
import json
from pathlib import Path
import sys

here = Path(__file__).resolve().parent
rer = here.parents[5]
sys.path.insert(0, str(rer))
from model.candidate_laws.mamenas_visser import candidate  # noqa: E402


def extract():
    source = (
        here.parents[1]
        / "gravity_geometry/row26_stationarity/interior_balance/spectral-stress.json"
    )
    data = json.loads(source.read_bytes())
    points = candidate.port_vectors()[0]
    labels = [
        [int(round(x)) if abs(x) <= 1 else (2 if x > 0 else -2) for x in row]
        for row in points
    ]
    records = []
    for src in data["sources"]:
        arms = []
        for arm in src["arms"]:
            edges = [
                dict(edge=v["edge"], bands=v["band"], counts=v["counts"])
                for v in arm["energy"]
            ]
            arms.append(dict(labels=arm["label_counts"], edges=edges))
        records.append(dict(port=src["port"], family=src["family"], arms=arms))
    return dict(
        ports=labels,
        seams=sorted(map(list, candidate.LABELLING)),
        seed=data["seed"],
        trials=data["trials_per_bank"],
        ordinary=data["ordinary_label_counts"],
        records=records,
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    path = here / "inputs.json"
    text = json.dumps(extract(), separators=(",", ":")) + "\n"
    if cli.parse_args().write:
        path.write_text(text)
    elif path.read_text() != text:
        raise SystemExit("Extract differs from packet inputs")
