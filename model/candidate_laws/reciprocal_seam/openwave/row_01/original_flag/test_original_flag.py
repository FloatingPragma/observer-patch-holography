"""Independent replay from the two charge responses, without the bay compiler."""

from fractions import Fraction
import json
from pathlib import Path
import shutil
import subprocess

import pytest


HERE = Path(__file__).resolve().parent
RECORD = json.loads((HERE / "readings.json").read_bytes())


def test_input_ledger():
    assert RECORD["openings"] == [0, 17]
    assert [c["owners"] for c in RECORD["contacts"]] == [[1, 3], [10, 11], [25, 66]]
    assert all(c["loads"] == [2, 0] for c in RECORD["contacts"])
    assert [s["orientation"] for s in RECORD["scans"]] == [
        "double_to_vacancy",
        "vacancy_to_double",
    ]
    for scan in RECORD["scans"]:
        assert [(v["total"], v["k"]) for v in scan["grid"]] == [
            *((12, k) for k in range(-12, 25)),
            (0, 0),
            (0, 3),
        ]
        words = scan["terms"]
        assert {(w["coin"], w["left"], w["right"]) for w in words} == {
            (c, s, 9 - s) for s in [4, 5] for c in [0, 1]
        }
        assert all(w["halves"] == (1 if w["left"] == 4 else -1) for w in words)
        assert scan["admitted"] == {
            "flag": "1/2",
            "echo": ["1", "1/2", "0"],
            "copiedThenPrivate": "1/2",
        }


def test_amplitudes_with_and_without_copy():
    for key, result in RECORD["programs"].items():
        signs, flags = key.split("/")
        assert signs == "+-+-"
        assert len(flags) == 5
        # Take the overlap by summing every ordered pair of paths.
        # A public report removes paths whose flags differ.
        bits = [int(x) for x in flags[1:]]
        assert str(Fraction(sum(bits), 4)) == result["flag"]
        for turns in [0, 1, 2]:
            overlaps = [(a == b, 1j ** (turns * (a - b))) for a in bits for b in bits]
            for copied in [False, True] if turns == 2 else [False]:
                value = sum(z for match, z in overlaps if match or not copied)
                assert value.imag == 0
                measured = (
                    result["copiedThenPrivate"] if copied else result["echo"][turns]
                )
                assert str(Fraction(value.real) / 16) == measured


def test_each_setting_on_each_word():
    found = set()
    for s in RECORD["scans"]:
        for row in s["grid"]:
            d, k = row["total"], row["k"]
            offset = d if s["orientation"] == "double_to_vacancy" else 0
            change = {4: offset - k, 5: offset + k - d}
            xs = [change[w["left"]] for w in s["terms"]]
            zs = [change[w["right"]] for w in s["terms"]]
            if (d, k) == (12, 0):
                assert xs == [w["change"] for w in s["terms"]]
                assert zs == [w["afterSwap"] for w in s["terms"]]
                assert RECORD["programs"][row["original"]] == s["admitted"]

            def check(key, blank, flags, drop):
                found.add(key)
                assert key.split("/")[1] == "".join(
                    str(int(b)) for b in [blank, *flags]
                )
                assert RECORD["programs"][key]["echo"] == (
                    ["1", "1/2", "0"] if drop else ["1", "1", "1"]
                )

            check(row["original"], True, [x == 0 for x in xs], d != 0 and k in (0, d))
            distinct = d != 0 and 2 * k != d
            check(
                row["swapped"],
                False,
                [abs(x) < abs(z) for x, z in zip(xs, zs, strict=True)],
                distinct,
            )
            for r, key in zip(xs, row["peerKeys"], strict=True):
                check(key, r == 0, [abs(x) == abs(r) for x in xs], distinct)
    assert found == RECORD["programs"].keys()


def test_collider_replay():
    collider = HERE.parents[5].parent / "large-defect-collider"
    if not (collider / "docs/LSS/bay-census.js").exists() or not shutil.which("node"):
        pytest.skip("Live replay needs Node and sibling large-defect-collider")
    output = subprocess.check_output(["node", HERE / "replay.mjs", collider])
    assert output == (HERE / "readings.json").read_bytes()


def test_repeated_reader_matches_the_blank_and_both_written_orders():
    data = json.loads((HERE / "repeated.json").read_bytes())
    assert data["openings"] == [-12, 0, 12]
    by_direction = {s["orientation"]: s for s in RECORD["scans"]}
    assert {(c["orientation"], c["k"]) for c in data["cases"]} == {
        (direction, k) for direction in by_direction for k in [0, 3, 6, 9]
    }
    for row in data["cases"]:
        k = row["k"]
        raw = by_direction[row["orientation"]]["terms"]
        signed = 1 if row["orientation"] == "double_to_vacancy" else -1
        for col, term in [("before", "change"), ("after", "afterSwap")]:
            assert row[col] == [0] + [signed * (12 - k if w[term] else k) for w in raw]
        mask = [
            abs(a) <= abs(b) for a, b in zip(row["before"], row["after"], strict=True)
        ]
        assert mask[0] and row["matched"] == (
            mask == [True] + [w["change"] == 0 for w in raw]
        )
        assert row["matched"] == (k in (0, 3))
        if row["matched"]:
            assert row["selectiveUnits"] == 16 and row["spectatorUnits"] == 64
    collider = HERE.parents[5].parent / "large-defect-collider"
    if (collider / "docs/LSS/bay-census.js").exists() and shutil.which("node"):
        assert (
            json.loads(
                subprocess.check_output(["node", HERE / "repeated.mjs", collider])
            )
            == data
        )
