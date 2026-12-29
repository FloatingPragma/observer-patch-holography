"""Decode solo endpoints, pair assignments and the held mass-ratio predictions."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations
import gzip
import json
from math import ceil, floor
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PI = HERE.parents[5]
RECOIL = PI / "energy/recoil"


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def merge_stages(stages):
    pages, totals = {}, Counter()
    for stage in stages:
        for u, (debit, credit, words) in stage.items():
            assert (debit, credit) == (totals[u, "out"], totals[u, "in"])
            for w in bytes.fromhex(words):
                assert w < 6
                totals[u, "out" if w < 3 else "in"] += 1
            pages[u] = pages.get(u, "") + words
    return pages


def balance_values():
    raw = load(HERE / "books.json.gz")
    old = load(RECOIL / "books.json.gz")
    serial = load(RECOIL / "serial-books.json.gz")
    priced = load(HERE.parent / "books.json.gz")
    follow = run_path(str(RECOIL / "read.py"))["follow"]
    near = {int(u): v for u, v in old["physicalNeighbours"].items()}
    priority = {int(u): v for u, v in old["priority"].items()}
    traps, donors = priced["traps"], priced["donors"]
    gains = (0, 1, 3)
    values = {}
    assert len(raw) == 10
    for label, row in raw.items():
        mode = label.split("-")[0]
        ids = [] if mode == "dark" else list(map(int, label.split("-")[1]))
        if mode == "dark":
            assert row == {"stages": [], "challenge": {}}
            continue
        expected = {traps[i] for i in ids}
        pages = merge_stages(row["stages"])
        if mode == "solo":
            (i,) = ids
            old_arm = old["arms"][f"solo/A/{2 * i}/0"]
            assert old_arm["donors"] == [donors[i]] and old_arm["pages"] == pages
            states, ambiguities, _, _ = follow(old_arm, near, priority)
            assert not ambiguities and len(states) == 1 and states[0][0] == (traps[i],)
        else:
            i, j = ids
            key = f"{2 * i},{2 * j}/00"
            if mode == "joint":
                arm = old["arms"][f"same/{key}"]
                assert arm["pages"] == pages and arm["donors"] == [donors[i], donors[j]]
                states, ambiguities, _, _ = follow(arm, near, priority)
                assert not ambiguities and len(states) == 1
                assert states[0][0] == (traps[j], traps[i])
                omit = ({0, 1, 2} - {i, j}).pop()
                assert priced["trials"][f"omit-{omit}"]["phases"][0]["pages"] == pages
            else:
                assert mode == "serial" and serial[key]["donors"] == [
                    donors[i],
                    donors[j],
                ]
                earlier = serial[key]["arms"]["serial01"]
                assert earlier["pages"] == pages and earlier["captures"] == [
                    [traps[i]],
                    [traps[j]],
                ]
                for source, stage in zip(ids, row["stages"], strict=True):
                    # Only the newly admitted donor's available unit moves on this stage.
                    assert [u for u in traps if str(u) in stage] == [traps[source]]
                    assert bytes.fromhex(stage[str(traps[source])][2])[0] >= 3
        records = row["challenge"]
        responding = []
        for i, u in enumerate(traps):
            if str(u) in records:
                assert records[str(u)] == [0, 1, "00"]
                v = near[u][0]
                slot = priced["priceChart"][str(v)][1].index(u)
                assert records[str(v)] == [0, 0, bytes([3 + slot]).hex()]
                responding.append(i)
        assert {traps[i] for i in responding} == expected and len(records) == 2 * len(
            expected
        )
        values[label] = F(sum(gains[i] for i in responding), len(responding))
    return values


def ratio(z, a, b):
    assert a < z < b
    return (z - a) / (b - z)


def tests(values):
    y = [values[f"solo-{i}"] for i in range(3)]

    def z(i, j, mode):
        return values[f"{mode}-{i}{j}"]

    ratios = [ratio(z(i, j, "serial"), y[i], y[j]) for i, j in ((0, 1), (1, 2))]
    # Predict the unconsulted A-C ratio and each reversed branch.
    r = ratios[0] * ratios[1]
    assert z(0, 2, "serial") == (y[0] + r * y[2]) / (1 + r)
    for i, j in combinations(range(3), 2):
        assert z(i, j, "joint") == y[i] + y[j] - z(i, j, "serial")
    return *ratios, r


def main():
    values = balance_values()
    assert tests(values) == (1, 1, 1)
    print("Serial A–B, B–C and held A–C work ratios:", tests(values))
    intervals = run_path(str(PI / "energy/rest_pair/spectrum.py"))["readings"]()
    centres = [(lo + hi) / 2 for lo, hi in intervals]
    controls = {f"solo-{i}": y for i, y in enumerate(map(F, [0, 1, 3]))}
    distances = {}
    for i, j in combinations(range(3), 2):
        a, b = intervals[i], intervals[j]
        lo, hi = a[0] / (a[0] + b[1]), a[1] / (a[1] + b[0])
        distances[i, j] = lo, hi
        d = centres[i] / (centres[i] + centres[j])
        y0, y1 = controls[f"solo-{i}"], controls[f"solo-{j}"]
        controls[f"serial-{i}{j}"] = y1 - (y1 - y0) * d
        controls[f"joint-{i}{j}"] = y0 + (y1 - y0) * d
        print(
            "Fractional distance from heavier endpoint, pair",
            i,
            j,
            (floor(lo * 10**9) / 10**9, ceil(hi * 10**9) / 10**9),
        )
    assert tests(controls) == (
        centres[1] / centres[0],
        centres[2] / centres[1],
        centres[2] / centres[0],
    )
    controls["joint-02"] += F(1, 10000)
    try:
        tests(controls)
    except AssertionError:
        pass
    else:
        raise AssertionError("Altered held reversal was accepted")
    assert min(lo for lo, hi in distances.values()) > F("0.000287")
    assert distances[0, 1][0] - distances[0, 2][1] > F("0.00452")
    assert distances[1, 2][0] - distances[0, 1][1] > F("0.051")
    print(
        "With negligible endpoint uncertainty, 0.00014 of the baseline suffices "
        "for disjoint error bands even against a response at the heavier endpoint."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
