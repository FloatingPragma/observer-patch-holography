"""Book the Level 1 contact from the deposited journal and replay its two detector banks."""

import argparse
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import sys

import numpy as np

from ...closed_field_work import measure as work
from ....row_26.charged_area_survey.measure import balanced_field
from .read import read

HERE = Path(__file__).resolve().parent


def acquire(collider, archive):
    if not __debug__:
        raise RuntimeError("The archived source verifier requires Python assertions.")
    sys.path.insert(0, str(collider / "science/sphere_light"))
    from chart import build

    wiring, event = work.source(archive)
    chart = build(wiring)
    edges = np.column_stack((chart.seam_a, chart.seam_b)).astype(int)
    incidence = np.zeros((chart.owners, chart.S), int)
    incidence[chart.seam_a, range(chart.S)] = 1
    incidence[chart.seam_b, range(chart.S)] = -1
    seam = edges.tolist().index([10, 13])
    face = chart.C.toarray()[:, 8].astype(int)
    if abs(face[seam]) != 1 or np.any(incidence @ face):
        raise ValueError("The launch must close around the enrolled contact.")
    native = {
        "edges": edges.tolist(),
        "baseline": balanced_field(chart, incidence, seam).tolist(),
        "loop": (face * face[seam]).tolist(),
    }
    replay = subprocess.run(
        ["node", str(HERE / "replay.mjs"), str(collider)],
        input=json.dumps(native), text=True, capture_output=True,
    )
    if replay.returncode:
        raise RuntimeError(replay.stderr)
    record = json.loads(replay.stdout)
    record.update(release=event["release"], run="level1", birth=event["birth"],
                  manifest_sha256=event["manifest_sha256"], journal_sha256=event["archive_sha256"])
    record["chart_sha256"] = sha256((collider / "science/sphere_light/chart.py")
                                     .read_text(encoding="utf-8").encode()).hexdigest()
    return record


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--collider", type=Path, required=True)
    parser.add_argument("--archive", type=Path, required=True)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    record = acquire(args.collider.resolve(), args.archive)
    result = read(record)
    output = HERE / "counts.json"
    if args.write:
        output.write_text(json.dumps(record, indent=2) + "\n", encoding="utf-8")
    elif record != json.loads(output.read_bytes()):
        raise ValueError("Collider replay differs from the deposited counts.")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
