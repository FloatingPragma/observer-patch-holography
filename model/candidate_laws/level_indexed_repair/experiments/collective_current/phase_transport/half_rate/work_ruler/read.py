"""Read priced columns from paired contact words; no purchases are inferred from coordinates."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
SP = run_path(str(HERE.parent / "spatial/positions.py"))


def load(p):
    return json.loads(gzip.decompress(p.read_bytes()))


def door_counts(chart, words, members):
    paid, got = defaultdict(list), defaultdict(list)
    totals = []
    for k, w in sorted(words.items(), key=lambda x: int(x[0])):
        u = int(k)
        issue = []
        for code in bytes.fromhex(w):
            label, op = divmod(code, 8)
            assert op < 6
            if op < 3:
                paid[u, chart[k][0][op]].append(label)
                issue.append(op)
            else:
                got[chart[k][1][op - 3], u].append(label)
        assert not issue or all(v == (issue[0] + i) % 3 for i, v in enumerate(issue))
        totals.extend(issue.count(i) for i in range(3))
    for u in members:
        for v in chart[str(u)][0]:
            assert v is not None and paid[u, v] == got[u, v] and got[v, u] == paid[v, u]
    return tuple(totals)


def differences(row, t, ref):
    stations = row["centres"]
    chart = row["chart"]
    motor = row["motor"]
    cut = row["cuts"][str(t)]
    prefix, cols = cut["pages"], cut["columns"]
    raw = cols["none/0"]["books"]
    names = sorted(map(int, raw))
    ca = str(stations[1])
    clock_slot = 3 + chart[ca][1].index(motor)
    offsets = Counter(v for a, b, *_ in row["early"] for v in (a, b))
    for site in set(ref["books"]) & set(raw):
        post = bytes.fromhex(prefix[site] + raw[site])[offsets[site] :]
        assert post.hex() == ref["books"][site]
    clocked = bytes.fromhex(prefix[ca])[offsets[ca] :]
    assert sum(x % 8 == clock_slot for x in clocked) == t
    assert bytes.fromhex(raw[ca])[0] % 8 < 3
    zero = door_counts(chart, raw, [*stations, motor])

    def difference(key):
        words = cols[key]["books"]
        merged = {u: prefix[u] + s for u, s in words.items()}
        door_counts(chart, merged, [*stations, motor])
        measured = door_counts(chart, words, [*stations, motor])
        marginal = tuple(a - b for a, b in zip(measured, zero, strict=True))
        assert min(marginal) >= 0
        return marginal

    signatures, readouts, rim = {}, {}, {}
    for n in (96, 192):
        full = [difference(f"{u}/{n}") for u in stations]
        sig = tuple(
            tuple(
                sum(col[3 * names.index(u) : 3 * names.index(u) + 3]) for u in stations
            )
            for col in full
        )
        squared = [
            F(sig[i][i] + sig[j][j] - sig[i][j] - sig[j][i], 3 * n)
            for i, j in ((0, 1), (1, 2), (0, 2))
        ]
        a, b, c = squared
        area = 4 * a * b - (a + b - c) ** 2
        assert min(squared) > 0 and area > 0
        d2 = area / (4 * (2 * a + 2 * b - c))
        assert 0 < d2 <= c / 4 and (d2 == c / 4) == (a == b)
        signatures[n] = full
        readouts[n] = (tuple(squared), d2)
        rim[n] = tuple(
            cols[f"{u}/{n}"]["rim"] - cols["none/0"]["rim"] for u in stations
        )
    if f"{motor}/96" in cols:
        assert difference(f"{motor}/96") != signatures[96][1]
    return signatures, readouts, rim


def audit():
    prior = load(HERE.parent / "spatial/books.json.gz")
    extras = load(HERE / "complement.json.gz")
    out = {}
    for level, rev in ((5, 0), (202, 0), (202, 1)):
        branches = load(HERE / f"books{level}-{rev}.json.gz")
        branches["4/0/4"] = extras[f"{level}/{rev}"]
        assert set(branches) == {"off/off/off", "0/0/0", "0/4/0", "4/0/4"}
        disc, _, _, orbits, motors, _ = SP["layout"](level, 0)
        baseline = None
        for name, row in branches.items():
            reference = prior[f"{level}/0/0/{rev}"][name]
            assert row["early"] == reference["early"]
            assert row["centres"] == [disc.sparse(r[0]) for r in orbits]
            assert row["motor"] == disc.sparse(motors[1])
            assert set(row["cuts"]) == {"1", str(2 if level == 5 else 3)}
            for t in row["cuts"]:
                sigs, ds, rim = differences(row, int(t), reference)
                assert all(
                    x > 0 if level == 202 else x == 0
                    for seq in rim.values()
                    for x in seq
                )
                if baseline is None:
                    baseline = sigs, ds, rim
                assert (sigs, ds, rim) == baseline
        for n, (squared, d2) in baseline[1].items():
            nums = tuple(v * (3 * n) for v in squared)
            assert all(v.denominator == 1 for v in nums)
            nums = tuple(map(int, nums))
            print(
                f"{level}/{rev} dose {n}: numerators {nums}, left:right squared {squared[0] / squared[1]}, "
                f"equal-projection d² {d2}, marginal artificial exits {baseline[2][n]}"
            )
            out[level, rev, n] = nums
    return out


if __name__ == "__main__":
    assert __debug__
    audit()
