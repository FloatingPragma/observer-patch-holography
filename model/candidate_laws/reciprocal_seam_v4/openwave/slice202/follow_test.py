"""Independent interval and field account for every allowed sharp three-holder input."""

from functools import cache
from itertools import permutations, product
import json
from pathlib import Path
import sys

from mpmath import iv

from model.candidate_laws.reciprocal_seam_v4.openwave.slice202 import follow


WORDS = tuple(permutations((0, 4, 5)))


def swap(w, j):
    x = list(w)
    x[0], x[j] = x[j], x[0]
    return tuple(x)


def square(z):
    return z.real**2 + z.imag**2


@cache
def independent(charge, write, strict_first, gate):
    initial = (5, 4, 0) if charge else (4, 5, 0)

    def price(word):
        # Flux points out of the common holder. Subtract each leaf charge change.
        a = write + 3 * ((word[1] == 5) - (initial[1] == 5))
        b = gate + 3 * (word[2] == 5)
        return iv.mpf(a * a + b * b) / 108

    g = iv.pi / 4
    v = {w: iv.mpc(int(w == initial)) for w in WORDS}
    copied = {w: iv.mpf(int(w == initial)) for w in WORDS}
    results = []
    for n, j in enumerate(([1, 2] if strict_first else [2, 1]) * 2, 1):
        out, marked = {}, {}
        for w in WORDS:
            z = swap(w, j)
            d = (price(z) - price(w)) / 2
            freq = iv.sqrt(g**2 + d**2)
            s = iv.sin(freq) / freq
            phase = g + (price(z) + price(w)) / 2
            out[w] = iv.mpc(iv.cos(phase), -iv.sin(phase)) * (
                iv.mpc(iv.cos(freq), d * s) * v[w] + iv.mpc(0, g * s) * v[z]
            )
            moved = (g * s) ** 2
            marked[w] = (1 - moved) * copied[w] + moved * copied[z]
        v, copied = out, marked
        if n % 2:
            continue
        assert 1 in sum(map(square, v.values())) and 1 in sum(copied.values())
        readings = dict(odd=sum(square(v[w] - v[swap(w, 2)]) for w in WORDS) / 4)
        for key, labels in (("occupied", (4, 5)), ("lower", (5,))):
            readings[key] = sum(square(v[w]) for w in WORDS if w[2] in labels)
            readings["copied_" + key] = sum(copied[w] for w in WORDS if w[2] in labels)
        results.append(readings)
    return results


def verify(case):
    a = case["archived"]
    c = a["charge"][0]
    f = a["strict_write"][0]
    assert sorted(a["loads"][:2]) == [0, 2] and a["settled"] == [1, 1, 0]
    assert f == c + 3 * (a["loads"][0] == 2)
    assert a["booked"] == [-c, c] and a["reset"] == [0, 0]
    for label, gate in (("v4", 0), ("shifted_gate", -1)):
        expected = independent(c, f, a["priority"][0] < a["priority"][1], gate)
        for row, calc in zip(case[label], expected, strict=True):
            for key, value in calc.items():
                assert abs(row[key] - value) < 2e-12
        assert (
            abs(follow.release(a, gate)[1]["occupied"] - case[label][1]["occupied"])
            < 1e-12
        )


def test_receipts():
    for name, count in [("follow.json", 11), ("follow_prefix.json", 12)]:
        data = json.loads(Path(__file__).with_name(name).read_bytes())
        assert len(data["cases"]) == count
        for case in data["cases"]:
            verify(case)


def verify_arrivals(path):
    original = json.loads(Path(__file__).with_name("follow_arrival.json").read_bytes())
    data = json.loads(path.read_bytes())
    for key in (
        "receiver",
        "key_offset_base",
        "supplier_offsets",
        "seed",
        "reference_manifest",
        "reference_range",
        "catalogue",
    ):
        assert data[key] == original[key]
    assert all(r["same_comparisons"] and all(r["arrival"]) for r in data["catalogue"])
    lo, hi = original["reference_range"]
    seen = {i for a in data["input_cases"] + data["catalogue"] for i in a["owners"]}
    for name in ("interior", "beyond"):
        for case in data[name]:
            verify(case)
            row = case["archived"]
            for key, load, (version, slot, initial) in zip(
                row["owners"], row["loads"], case["arrival"], strict=True
            ):
                assert (
                    load == initial
                    and 0 <= version <= data["version_limit"]
                    and 0 <= slot <= 3
                )
                assert (version > 7904) == (name == "beyond")
                assert (lo <= key <= hi) == (name == "interior")
                assert key not in seen
                seen.add(key)


def test_arrivals():
    path = Path(__file__).with_name("follow_arrival.json")
    verify_arrivals(path)
    report = json.loads(path.read_bytes())
    assert len(report["interior"]) == 8 and not report["beyond"]
    assert all(not any(a["arrival"]) for a in report["input_cases"])


def test_entire_input_family():
    for c, initial, first, gate in product((-3, 0), (0, -3), (True, False), (0, -1)):
        a, b = independent(c, c - initial, first, gate)
        assert 0 in a["occupied"] - a["copied_occupied"]
        assert 0 in a["lower"] - a["copied_lower"]
        assert b["occupied"] - b["copied_occupied"] > 0.242
        assert abs(b["odd"] - 0.5) > 0.0097
        if c == 0 and not first:
            assert 0 in b["lower"] - b["copied_lower"]


if __name__ == "__main__":
    if not __debug__ or len(sys.argv) != 2:
        raise SystemExit("Run with assertions enabled and one arrival JSON path")
    verify_arrivals(Path(sys.argv[1]))
    print("Checked catalogue replay, journal filters and release predictions")
