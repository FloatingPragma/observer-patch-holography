"""Decode the two detector journals and compare the masked slots with the loader key."""

import argparse
from fractions import Fraction as F
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
STEP = HERE.parents[3] / "photon/phase_pairs/chamber/loading/step"
METER = run_path(str(STEP / "check_step.py"))
ERROR = METER["WORK_ERROR"]


def work(row):
    words = METER["read_words"](row, 230854, (25405, 51546), 12)
    scale = 3 * METER["G"] * METER["T"]
    slopes = [(8 * words[i + 1] - words[i]) / scale for i in range(0, 12, 2)]
    return slopes[2] - slopes[3], slopes[0] - slopes[1], words


def reference():
    old = METER["read_archive"](STEP / "books.json.gz")
    actual = {key: work(row)[:2] for key, row in old.items()}
    assert ERROR < F(3974, 10**6)
    for key, expected in {
        "real-plus": (-256, 0),
        "imag-plus": (0, 256),
        "real-minus": (256, 0),
        "imag-minus": (0, -256),
        "left-spill": (0, 0),
        "right-spill": (0, 0),
    }.items():
        assert all(
            abs(x - y) <= ERROR for x, y in zip(actual[key], expected, strict=True)
        )
    return actual


def classify(rows):
    """Only the reference, error bound and unknown detector words enter this step."""
    labels = {}
    reports = {}
    for slot, row in sorted(rows.items()):
        real, perpendicular, words = work(row)
        kinds = [
            kind
            for kind, target in (("zero", -256), ("third", 128), ("off", 0))
            if abs(real - target) <= ERROR
        ]
        assert len(kinds) == 1
        kind = kinds[0]
        # Before choosing any sign, the first channel fixes the squared size on
        # the held channel. The independent perpendicular reference fixes its orientation.
        if kind == "third":
            METER["encloses"](abs(perpendicular), ERROR, +1, 3 * 128**2)
            phase = 1 if perpendicular > 0 else -1
        else:
            assert abs(perpendicular) <= ERROR
            phase = 0 if kind == "zero" else None
        labels[slot] = phase
        reports[slot] = (real, perpendicular, words)
        print(slot, kind, phase, f"{float(real):.6f}", f"{float(perpendicular):.6f}")
    return labels, reports


def compare(key, labels, reports):
    assert key.keys() == labels.keys()
    controls = {}
    for slot, (left, sign, rephased) in key.items():
        assert labels[slot] == (sign if left == 31 else None)
        controls[left, sign, rephased] = reports[slot][2]
    assert len(controls) == 8
    # Test the separation of all three full-exposure reference vectors. The
    # chord is invariant under a common rotation of the two meter channels.
    vectors = {labels[k]: reports[k][:2] for k in key if labels[k] is not None}
    for a, b in ((1, -1), (1, 0), (-1, 0)):
        distance_squared = sum(
            (x - y) ** 2 for x, y in zip(vectors[a], vectors[b], strict=True)
        )
        assert distance_squared > F(44339, 100) ** 2
    for sign in (-1, 0, 1):
        assert controls[31, sign, 0] == controls[31, sign, 1]
    for key in ((30, 1, 0), (32, -1, 1)):
        words = controls[key]
        assert words[:2] == words[2:4] and words[4:6] == words[6:8]


def common_receipt():
    source = HERE.parents[1]
    archive = METER["read_archive"](source / "books.json.gz")
    local = run_path(str(source / "read.py"))
    q = local["METER"]["weights"]()
    signatures = []
    for name in ("original", "same", "opposite", "zero"):
        arm = archive["arms"][name]
        path, dates = local["flight"](arm, q)[:2]
        k = next(
            i for i, u in enumerate(path) if i and u == 1574 and dates[i - 1][1] == 2320
        )
        assert dates[k - 1] == (2322, 2320)
        row = arm["books"]["1574"]
        length = path[:k].count(1574) + path[1 : k + 1].count(1574)
        signatures.append((path[k - 1], *row[:3], bytes.fromhex(row[3])[:length]))
    assert len(set(signatures)) == 1
    caught = METER["read_archive"](source / "caught_response/books.json.gz")
    assert set(caught) == {"original", "same", "opposite", "zero"}
    base = caught["original"]["trials"]
    assert set(base) == {"retained", "parked"}
    assert all(
        set(trials) == {"idle", "forward", "backward"} for trials in base.values()
    )
    assert all(arm["trials"] == base for arm in caught.values())
    full = METER["read_archive"](source / "caught_response/full_books/books.json.gz")[
        "arms"
    ]
    for left, right in (("original", "opposite"), ("same", "zero")):
        assert full[left]["local"]["1574"] == full[right]["local"]["1574"]
    assert full["same"]["couriers"] == full["zero"]["couriers"]
    print(
        "Same local input at 1574 for four grants: payer, opening hand/issues/credits, new words",
        signatures[0],
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--blind",
        action="store_true",
        help="score the books without reading the loader key",
    )
    args = parser.parse_args()
    reference()
    rows = METER["read_archive"](HERE / "books.json.gz")
    labels, reports = classify(rows)
    if not args.blind:
        key = json.loads((HERE / "preparations.json").read_text())
        compare(key, labels, reports)
        common_receipt()


if __name__ == "__main__":
    assert __debug__
    main()
