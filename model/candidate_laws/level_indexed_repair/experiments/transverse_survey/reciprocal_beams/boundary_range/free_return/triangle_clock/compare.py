"""Summarize complete-clock feasibility, free perimeters and conditional area floors."""

from argparse import ArgumentParser
from fractions import Fraction as Q
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from read_triangle import PAIRS, load, site_books  # noqa: E402
from perimeter import class_floor  # noqa: E402


def run():
    arms = load(HERE / "triangle-readings.json.gz")
    assert len(arms) == 80
    groups = {}
    for seed in range(1499, 1504):
        odd = []
        caps = []
        widths = {}
        for mask in range(16):
            sites = site_books(seed, mask)
            bits = [sites[h]["debit"] - sites[h]["credit"] - 3 for h in (4, 6, 0, 2)]
            assert set(bits) <= {0, 1}
            arm = arms[f"{seed}/{mask}"]
            p = Q(arm["jointPerimeter"]["limit"])
            caps.append(p)
            if sum(bits) % 2:
                odd.append(p)
            assert Q(arm["perimeterInLightCredits"]) >= p
            assert sum(arm["triangleFirstTarget"].values()) > 0
            for a, b in PAIRS:
                key = f"{a}/{b}"
                width = Q(arm["affineClocks"][key]["infimumWidth"])
                assert width > 1 and 0 < Q(arm["affineClocks"][key]["rateFraction"]) < 1
                assert Q(arm["rateProducts"][key]) <= 1
                widths.setdefault(key, []).append(width)
        groups[str(seed)] = dict(
            pairedWidths={
                k: list(map(str, (min(v), max(v)))) for k, v in widths.items()
            },
            perimeterRange=list(map(str, (min(caps), max(caps)))),
            oddMeanSquarePerimeter=str(sum(p * p for p in odd) / len(odd)),
            floorInSqrt3Ln3=str(class_floor(odd)),
        )
    sample = arms["1503/0"]
    assert sample["affineClocks"]["13/47"]["infimumWidth"] == "229/101"
    return dict(
        openings=groups,
        held1503Placement0=dict(
            clocks=sample["affineClocks"]["13/47"], area=sample["jointPerimeter"]
        ),
    )


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Assertions required")
    raw = json.dumps(run(), indent=2) + "\n"
    out = HERE / "comparison.json"
    if args.record:
        out.write_text(raw)
    assert out.read_text() == raw
    print(
        "All clock exclusions, free perimeter certificates and five odd-group calibration floors replayed."
    )
