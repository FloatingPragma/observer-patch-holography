"""Test whether a common experiment can subsequently reveal the admitted donor."""

from argparse import ArgumentParser
from dataclasses import fields
import json
from pathlib import Path
from runpy import run_path

import numpy as np

HERE = Path(__file__).resolve().parent
source = run_path(str(HERE / "acquire.py"))
rig = source["rig"]


def different(a, b):
    if isinstance(a, np.ndarray):
        return a.dtype != b.dtype or not np.array_equal(a, b)
    if isinstance(a, tuple):
        return len(a) != len(b) or any(different(x, y) for x, y in zip(a, b))
    return a != b


def differences(a, b):
    assert vars(a).keys() == vars(b).keys() and type(a) is type(b)
    opening = [
        f.name
        for f in fields(a.a)
        if different(getattr(a.a, f.name), getattr(b.a, f.name))
    ]
    mismatches = [
        k
        for k in sorted(vars(a))
        if k != "a" and different(getattr(a, k), getattr(b, k))
    ]
    return dict(openingDifferences=opening, continuationDifferences=mismatches)


def run():
    reference_frames = source["aperture"]["prefix"]["prepared_frames"]()

    def compare(banks, basestart, gates, region, mask, accepted, ref):
        change = differences(*banks)
        if accepted:
            arm, m, original, _, report, *rest = next(reference_frames)
            assert m == mask and report["receiverCredits"] == ref["reportCredits"]
            assert arm == (
                "baseline"
                if report["receiverCredits"][1] - report["receiverCredits"][0] == 526
                else "annulus"
            )
            change["ungated"] = differences(banks[0], original)
        return change

    measured = source["run"](compare)
    assert next(reference_frames, None) is None
    return measured


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions")
    out = json.dumps(run(), indent=2, sort_keys=True) + "\n"
    target = HERE / "continuations.json"
    if args.record:
        target.write_text(out)
    assert target.read_text() == out
    print(
        "Compared all admitted and deferred native continuation data on 32 paired preparations."
    )
