"""Separate coverage check on the small closed Level 202 chart of the LDC catalogue."""

from argparse import ArgumentParser
from fractions import Fraction
from itertools import combinations
import json
from math import cos

from ..pair_response import measure as native

DATA = native.LDC / "docs/LSS/data/observer-readings"
PIN = "4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47"


def coverage(mounted):
    if mounted:
        assert (
            native.sha(native.MANIFEST.parents[1] / "level202-r3000/manifest.json")
            == PIN
        )

    def get(name, sha):
        path = DATA / (name + ".json")
        assert native.sha(path) == sha
        body = json.loads(path.read_text())
        assert body["manifest_sha256"] == PIN and body["release"] == native.RELEASE
        return body

    modes = get(
        "modes", "b98b56353ce5d1aa4c0286e54d5aa2f2e1a53621ec528b9d9819c5ab5c096598"
    )
    changed = get(
        "changed", "3765f0b0c17d09753f2b13cbe3e02f2de875a2a2f94cf2503c7546e3ced064cc"
    )
    supported = get(
        "supports", "674a46acbb60c407821ad0f1ff0a93b5c5b14ab75e0d4489d8d36b8423da0c65"
    )
    listeners = supported["listeners"]
    assert set(listeners) == set(modes["listeners"])
    all_lines = {i["id"] for i in modes["modes"]}
    visible = {k: {i["id"] for i in modes["modes"] if i[k]} for k in listeners}
    assert all_lines - visible["near"] - visible["far"] == {13, 18}
    assert changed["trials"]["joint"]["frequencies"] == len(all_lines) == 27
    assert changed["trials"]["joint"]["degrees"] == [len(visible[k]) for k in listeners]
    for trial in supported["supports"]:
        ix = {
            m["id"]
            for m in modes["modes"]
            if ("p" if m["excited"] else str(int(m["lambda"]))) in trial["factors"]
        }
        assert len(ix) == trial["frequencies"]
        assert trial["listener_degrees"] == [len(ix & visible[k]) for k in listeners]
    choices = [
        s
        for n in (1, 2)
        for s in combinations(listeners, n)
        if set.union(*(visible[k] for k in s)) == all_lines
    ]
    assert choices == [("isolated", "connected")]
    for m in modes["modes"]:
        assert (
            abs(2 * (1 + cos(m["radians_per_sample"])) - (4 - m["lambda"] / 9)) < 1e-12
        )
    predictions = {
        m["id"]: str(4 - Fraction(int(m["lambda"]), 9))
        for m in modes["modes"]
        if not m["excited"]
    }
    assert predictions == {13: "10/3", 18: "29/9"}
    return [modes["listeners"][k] for k in choices[0]], predictions


if __name__ == "__main__":
    p = ArgumentParser()
    p.add_argument("--archive-only", action="store_true")
    print(coverage(not p.parse_args().archive_only))
