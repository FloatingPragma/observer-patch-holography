"""Check the stored-work and equal-echo control and a conditional two-interval balance."""

from fractions import Fraction
import gzip
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
KICKS = HERE.parent / "coast_masses/kicks"


def storage_control():
    instruments = runpy.run_path(str(KICKS / "read.py"))
    with gzip.open(KICKS / "books.json.gz", "rt") as stream:
        archive = json.load(stream)
    doors, cases = archive["roster"], archive["cases"]
    blank = cases["store/0/0"]["inquiry"]
    counts = []
    for dose in range(8):
        case = cases[f"store/{dose}/0"]
        received = instruments["decode"](case["prepare"], doors).get(2044, [])
        assert [(incoming, peer) for incoming, peer, _ in received] == [
            (True, 2021)
        ] * dose
        assert case["inquiry"] == blank
        pages = instruments["decode"](case["inquiry"], doors)
        sent, answered, stretch_squared = instruments["caller_readout"](pages)
        assert (sent, answered, stretch_squared) == ([0, 2], [2, 6], 2)
        counts.append(instruments["target_task_count"](case, doors))
    assert counts == list(range(8))
    # Identical complete inquiries force a common estimate at both ends of the range.
    midpoint = Fraction(max(counts) + min(counts), 2)
    assert max(abs(n - midpoint) for n in counts) == Fraction(7, 2)
    print("Identical inquiry books at all eight work counts, from zero through seven.")


def gamma_from_stretch(stretch):
    return (stretch + 1 / stretch) / 2


def calibration_example():
    # A synthetic collinear calibration with verified coasts; no native speed inputs.
    first, middle, last = map(gamma_from_stretch, map(Fraction, (2, 3, 4)))
    intervals = [middle - first, last - middle]
    light, heavy = [[mass * change for change in intervals] for mass in (24, 72)]
    assert light == [10, 11] and heavy == [30, 33]
    assert heavy[0] / light[0] == 3
    assert heavy[0] * light[1] / light[0] == heavy[1]
    print("Matched-speed example: 10 and 30 on the first interval predict 33 from 11.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    storage_control()
    calibration_example()
