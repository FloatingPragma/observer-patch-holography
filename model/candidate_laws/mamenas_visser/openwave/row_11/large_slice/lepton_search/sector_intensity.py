"""Compare two-reader intensity changes at marked and clear ports of the 10M cut."""

import gzip
import json
from math import log, sqrt

import numpy as np

from model.experiments.mamenas_visser_formation.dynamic_slice import source_words

from ....row_22.archive_colour_families import measure as archive


def census():
    receipt = json.loads(gzip.decompress(archive.RECEIPT.read_bytes()))
    run = json.loads(archive.RUN.read_bytes())
    owners = receipt["excerpts"]
    source = receipt["source"]
    archive.verify_excerpt(owners, run["archive"], source)
    if source["word_sha256"] != run["summary"]["records_sha256"]["words"]:
        raise ValueError("Sector accession differs from the enrolled cloud run")
    marks, clicks = [], []
    for owner in owners:
        word = int(owner["sector_word"])
        expected = source_words(202, (int(owner["owner"]),), "native")[0]
        if word != expected:
            raise ValueError("Protected word differs from the registered owner reading")
        marks.extend((word >> np.arange(12)) & 1)
        words = np.frombuffer(bytes.fromhex(owner["clicks_hex"]), dtype="<u2").reshape(1000, 2, 1)
        clicks.append(((words >> np.arange(12)) & 1).astype("i1"))
    marks = np.asarray(marks)
    readings = np.concatenate(clicks, axis=2)
    comparisons = []
    midpoint = None
    for half, panel in enumerate(np.split(readings, 2)):
        changes = np.diff(panel, axis=0)
        for parity in range(2):
            # Compare disjoint dates within each contrast. Different contrasts
            # may overlap; simultaneous coverage uses the union bound.
            score = np.prod(changes[parity::2], axis=1)
            samples = [score[:, marks == sector] for sector in (0, 1)]
            means = [float(sample.mean()) for sample in samples]
            half_width = sqrt(2 * log(8 / 0.01) * sum(1 / sample.size for sample in samples))
            comparisons.append({
                "first_sweep_of_first_pair": half * 500 + parity + 1,
                "pairs_per_port": len(score),
                "clear_marked_means": means,
                "clear_minus_marked": means[0] - means[1],
                "simultaneous_99_half_width": half_width,
            })
            if parity == 0 and half == 0:
                midpoint = sum(means) / 2
            if parity == 0 and half == 1:
                classification = (score.mean(axis=0) < midpoint).astype(int)
                hits = [int(np.sum((classification == marks) & (marks == sector))) for sector in (0, 1)]
    return {
        "reported_rows": [o["reported_row"] for o in owners],
        "bits_read": readings.size,
        "clear_marked_ports": np.bincount(marks).tolist(),
        "panels": comparisons,
        "first_panel_label_midpoint": midpoint,
        "held_correct_clear_marked_ports": hits,
    }


if __name__ == "__main__":
    print(json.dumps(census(), indent=2, allow_nan=False))
