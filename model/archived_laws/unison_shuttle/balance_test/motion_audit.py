"""Compare all rows and limits at receiver 0 with the saved 1279 copy."""

from hashlib import sha256
import json
from pathlib import Path
import sys

from . import motion
from .delivery import open_copy


def run(roots):
    book = json.loads((motion.HERE / "motion.json").read_bytes())
    assert (
        book["plan"]
        == sha256((motion.HERE / "MOTION_PLAN.md").read_bytes()).hexdigest()
    )
    for seed, root in zip(motion.SEEDS, roots, strict=True):
        item = book["histories"][seed]
        info, tape, hands, manifest = open_copy(root, 0)
        assert manifest == item["manifest"]
        receipts = json.loads((root / "receipts.json").read_bytes())[
            f"shuttle/L3-{seed}/quiet"
        ]
        receipt = next(r for r in receipts if r["receiver"] == 0)
        assert receipt["active_sha256"] == item["receiver"]["active_sha256"]
        samples = motion.samples(info, tape)
        for name, rows in zip(("motion", "guide"), samples, strict=True):
            actual = motion.summarize(rows, info["passes"], name == "motion")
            assert actual == item[name], (seed, name)
        print(seed, receipt["seal"], *(len(rows[0]) for rows in samples), flush=True)
        del info, tape, hands


if __name__ == "__main__":
    run(list(map(Path, sys.argv[1:])))
