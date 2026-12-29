"""Retain the placement partitions induced by each observer's actual full prefix."""

import json
from argparse import ArgumentParser
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
prefixes = run_path(str(HERE.parent / "prefixes.py"))


def acquisition():
    rows = prefixes["prefix_frames"]()
    summary = {}
    for arm in ("baseline", "annulus"):
        labels = {}
        for h in (4, 43):
            ids = {}
            sequence = []
            for mask in range(16):
                record = rows[arm, mask][h]
                sequence.append(ids.setdefault(record, len(ids)))
            labels[str(h)] = sequence
        summary[arm] = labels
    return summary


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Assertions are required")
    text = json.dumps(acquisition(), indent=2, sort_keys=True) + "\n"
    output = HERE / "joint.json"
    if args.record:
        output.write_text(text)
    assert output.read_text() == text
    print("Verified the exact local-history partitions on all 32 source preparations.")
