"""Bounds from complete intervals between successive local clock marks."""

from fractions import Fraction
from pathlib import Path
from runpy import run_path


def ratio_bounds(science, reference, variation):
    """S/R when the longest complete local period is at most K times the shortest."""
    assert 1 < science < reference - 1 and variation >= 1
    early_min = science - 1
    late_max = reference + 1 - science
    early_max = science + 1
    late_min = reference - science - 1
    lower = Fraction(early_min, early_min + variation * late_max)
    upper = Fraction(variation * early_max, variation * early_max + late_min)
    return lower, upper


def compare(slow, fast, variation):
    return ratio_bounds(*slow, variation)[0] - ratio_bounds(*fast, variation)[1]


def examples(slow, fast):
    assert slow == (21, 24) and fast == (18, 24)
    assert compare(slow, fast, 1) == Fraction(1, 24)
    margin = compare(slow, fast, Fraction(11, 10))
    assert margin == Fraction(201, 15799)
    # 20/(20+4K) > 19K/(19K+5) iff 76K^2 < 100.
    for k in (Fraction(1), Fraction(11, 10), Fraction(8, 7), Fraction(23, 20)):
        assert (compare(slow, fast, k) > 0) == (19 * k**2 < 25)
    return margin


def nested_echo_margin(variation):
    """Read the four echo events and bound the inner fraction on each held trial."""
    law = next(
        p for p in Path(__file__).resolve().parents if (p / "engine.py").is_file()
    )
    bench = law / (
        "experiments/source_cone_geometry/free_release/ow26_closure/"
        "enclosed_current/free_path/source_bearing/nested_echo"
    )
    echo = run_path(str(bench / "read.py"))
    load = echo["METER"]["load"]
    held = load(bench.parents[1] / "held.json.gz")["202/1477"]["5/96/9"]
    training = load(bench.parents[1] / "training.json.gz")["202/1477"]
    roster = {int(u): c for u, c in training["roster"].items()}
    runs = load(bench / "books.json.gz")
    limits = {}
    for name in ("inner", "outer"):
        (a, b, c, d), _, _ = echo["measure"](runs[name], roster, held)
        assert a < b - 1 and b < c - 1 and c < d - 1
        inner_min, inner_max = c - b - 1, c - b + 1
        outside_min, outside_max = (b - a - 1) + (d - c - 1), (b - a + 1) + (d - c + 1)
        limits[name] = (
            Fraction(inner_min, inner_min + variation * outside_max),
            Fraction(variation * inner_max, variation * inner_max + outside_min),
        )
    return limits["inner"][0] - limits["outer"][1]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    bins = run_path(str(Path(__file__).with_name("read.py")))["measure"]()
    print("Lower margin at K = 11/10:", examples(bins[356], bins[358]))
    gap = nested_echo_margin(Fraction(11, 10))
    assert gap == Fraction(17, 78)
    print("Nested-echo inner fraction difference at K = 11/10 exceeds", gap)
