"""Cold-check real jobs, and predict the range of joint purchases before reading sales."""

from collections import Counter
from fractions import Fraction
from math import ceil, floor
from pathlib import Path
from runpy import run_path
import gzip
import json
import sys


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def contacts(words, chart):
    outgoing, incoming = Counter(), Counter()
    for key, text in words.items():
        u = int(key)
        for w in bytes.fromhex(text):
            assert 0 <= w < 6
            v = chart[str(u)][w // 3][w % 3]
            if w < 3:
                outgoing[u, v] += 1
            else:
                incoming[v, u] += 1
    assert outgoing == incoming
    return outgoing


def profiles(guide):
    modes = run_path(str(guide / "work_ratio/native.py"))["modes"]
    filters, _ = modes(run_path(str(guide / "read.py")))
    turns = {"flat": [36] * 31}
    for name, profile in zip(("even", "odd"), filters, strict=True):
        shape = [round(12 * x / profile[20]) for x in profile]
        for i in (9, 21):
            shape[i] = 3 * round(4 * profile[i] / profile[20])
        assert shape[20] == 12
        for sign in (1, -1):
            turns[f"{name}{sign:+}"] = [36 + sign * x for x in shape]
    for sign in (-1, 1):
        profile = [36] * 31
        profile[9] -= 6 * sign
        profile[21] += 6 * sign
        turns[f"attachment{sign:+}"] = profile
    return turns


def sale_reading(row, chart, buyers):
    science, sale = (contacts(row[tag], chart) for tag in ("science", "sales"))
    assert all(u in buyers for u, v in sale) and all(v not in buyers for u, v in sale)
    for u in buyers:
        arrivals = bytes.fromhex(row["science"].get(str(u), ""))
        assert all(3 <= w < 6 for w in arrivals)
        orders = bytes.fromhex(row["sales"].get(str(u), ""))
        assert tuple(orders) == tuple(i % 3 for i in range(len(orders)))
    sold = [sum(n for (u, v), n in sale.items() if u == b) for b in buyers]
    deposits = [sum(n for (u, v), n in science.items() if v == b) for b in buyers]
    assert sold == [
        max(0, d + row["paid"].get(str(u), 0) - 1) for u, d in zip(buyers, deposits)
    ]
    assert row["refusals"] == [int(sold[0] > sold[1]), 0, 1]
    assert row["pairs"] == min(sold)
    return sold, deposits


def forecasts(old, occupied, target, source):
    """Poisson counting bound. Only the original contact chart and initial doors enter."""
    near = [r[0] for r in old["chart"]]
    tip = {i: old["sides"][i][0] for i in occupied}
    core = list(range(31)) + list(tip.values())
    rhs = [Fraction(row.count(target)) for row in near[:31]]
    for j, u in tip.items():
        assert set(near[u]).intersection(core) == {j}
        rhs[j] += Fraction(near[u].count(target), 3)
    pivots, load = [], []
    for i, val in enumerate(rhs):
        p = Fraction(3) - Fraction(int(i in tip), 3)
        if pivots:
            val += load[-1] / pivots[-1]
            p -= 1 / pivots[-1]
        assert p > 0
        pivots.append(p)
        load.append(val)
    h = {}
    for i in reversed(range(31)):
        h[i] = (load[i] + h.get(i + 1, 0)) / pivots[i]
    for j, u in tip.items():
        h[u] = (h[j] + near[u].count(target)) / 3
    h[target] = Fraction(1)
    mid = sum(n * h[u] for u, n in source.items())
    low = high = mid
    for u in core:
        d = old["hands"][u]
        v = [h.get(near[u][(d + k) % 3], 0) for k in range(3)]
        assert sum(v) == 3 * h[u]
        prefix = [0, v[0] - h[u], v[0] + v[1] - 2 * h[u]]
        low += min(prefix)
        high += max(prefix)
    return max(0, ceil(low) - 1), max(0, floor(high) - 1)


def check(guide, level):
    parent = run_path(str(guide / "read.py"))
    old = load(guide / f"level{level}.json.gz")
    panel = load(Path(__file__).with_name(f"books{level}.json.gz"))
    buyers = panel["buyers"]
    chart = panel["chart"]
    openings = {"left": {9: 384}, "right": {21: 384}, "two": {9: 192, 21: 192}}
    target = [old["sides"][i][0] for i in (10, 20)]
    assert buyers == [old["sites"][u] for u in target]
    assert panel["path"] == old["sites"][:31]
    predictions = {}
    for on in (True, False):
        for name, source in openings.items():
            windows = [forecasts(old, (9, 21) if on else (), v, source) for v in target]
            predictions[f"{int(on)}/{name}"] = windows
            print(
                level,
                on,
                name,
                "solo",
                windows,
                "pairs",
                tuple(map(min, zip(*windows))),
            )
    on_lo, off_hi = predictions["1/two"], predictions["0/two"]
    assert min(a for a, b in on_lo) > min(b for a, b in off_hi)
    for on in (True, False):
        for name in ("left", "right"):
            assert min(b for a, b in predictions[f"{int(on)}/{name}"]) <= 1
    # Unseal the matched sales and their confirmed issues.
    read = {}
    shapes = profiles(guide)
    for label, row in panel["cases"].items():
        on, name = label.split("/")
        if on == "1" and name in shapes:
            turns = dict(zip(panel["path"], shapes[name], strict=True))
            for j, u in zip((9, 21), panel["tips"], strict=True):
                turns[u] = shapes[name][j] // 3
            directed = contacts(row["science"], chart)
            assert directed == Counter(
                {(u, v): n for u, n in turns.items() for v in chart[str(u)][0]}
            )
            assert row["paid"] == {
                str(u): 3 * n - sum(turns.get(v, 0) for v in chart[str(u)][0])
                for u, n in turns.items()
                if u in panel["path"]
            }
        sold, deposits = sale_reading(row, chart, buyers)
        read[label] = (min(sold), sum(sold) - 2 * min(sold))
        if name in openings:
            assert row["paid"] == {
                str(panel["path"][u]): n for u, n in openings[name].items()
            }
            assert all(
                lo <= s <= hi
                for (lo, hi), s in zip(predictions[label], sold, strict=True)
            )
            if name != "two":
                # Independently cleared, one-unit free releases in the public signed books.
                (src,) = openings[name]
                trial = f"{6 if on == '1' else 0}/pulse{src - 15:+d}"
                archive = (
                    old
                    if on == "1"
                    else load(guide / "work_ratio" / f"control{level}.json.gz")
                )
                cached = {}
                counts = Counter()
                for which in archive["cases"][trial]["flights"][:384]:
                    if which not in cached:
                        origin, dest, visits = parent["read_flight"](
                            archive["books"][which], old["chart"]
                        )
                        assert origin == src
                        cached[which] = old["sites"][dest]
                    counts[cached[which]] += 1
                assert [counts[u] for u in buyers] == deposits
    cases = panel["cases"]
    assert cases["1/odd+1"]["sales"] == cases["1/direct-odd"]["sales"]
    filters, _ = run_path(str(guide / "work_ratio/native.py"))["modes"](parent)
    for sign in (-1, 1):
        row = cases[f"1/attachment{sign:+}"]
        flat = cases["1/flat"]
        assert row["sales"] == flat["sales"] and row["refusals"] == flat["refusals"]
        assert sum(row["paid"].values()) == sum(flat["paid"].values())
        counts = Counter()
        for factor, arm in ((1, row), (-1, flat)):
            for (u, v), n in contacts(arm["science"], chart).items():
                counts[u] += factor * n
        delta = [Fraction(counts[u], 3) for u in panel["path"]]
        assert [sum(w * t for w, t in zip(f, delta, strict=True)) for f in filters] == [
            0,
            12 * sign,
        ]
    assert not cases["1/direct-odd"]["science"]
    for sign in ("+1", "-1"):
        assert read["1/odd" + sign] == (23, 24) and read["0/odd" + sign] == (22, 22)
        assert sum(cases["1/odd" + sign]["paid"].values()) == 1164
    assert sum(cases["1/flat"]["paid"].values()) == 1164
    assert read["1/flat"] == (35, 0) and read["0/flat"] == (33, 0)
    assert read["1/even+1"] == (47, 0) and read["1/even-1"] == (23, 0)
    for name in ("flat", "even+1", "even-1", "odd+1", "odd-1", "left", "right", "two"):
        assert cases["1/" + name]["paid"] == cases["0/" + name]["paid"]
    assert read["1/left"] == read["1/right"] == (0, 76)
    assert read["1/two"][0] == 37 and read["0/two"] == (32, 0)
    print(level, "observers", buyers, "same-dose release", read["1/two"], read["0/two"])


def held(guide, level):
    plan = run_path(str(Path(__file__).with_name("freeze.py")))
    predictions = plan["predict"](guide, level)
    old = load(guide / f"level{level}.json.gz")
    d = load(Path(__file__).with_name(f"held{level}.json.gz"))
    assert (
        set(d["cases"])
        == set(d["free"])
        == {m + "/" + n for m in plan["MASKS"] for n in plan["MIX"]}
    )
    assert d["buyers"] == [old["sites"][old["sides"][i][0]] for i in (10, 20)]
    read_flight = run_path(str(guide / "read.py"))["read_flight"]
    chart = {int(key): r for key, r in d["chart"].items()}
    dec = []
    for book in d["books"]:
        src, dest, visits = read_flight(book, chart)
        paid = contacts(dict(book), d["chart"])
        dec.append((src, dest, visits, paid))
    for which, row in d["cases"].items():
        cut, name = which.split("/")
        source = {
            d["path"][j]: n for j, n in zip((9, 21), plan["MIX"][name], strict=True)
        }
        assert source == {int(k): v for k, v in row["paid"].items()}
        targets = set(d["path"]) | {
            old["sites"][old["sides"][i][0]] for i in plan["MASKS"][cut]
        }
        hand = dict(zip(old["sites"], old["hands"], strict=True))
        origins = (u for u, n in source.items() for _ in range(n))
        deposits = Counter()
        bought = Counter()
        for expected, index in zip(origins, d["free"][which], strict=True):
            src, dest, visits, paid = dec[index]
            assert expected == src and dest not in targets
            for u, (first, n) in visits.items():
                assert u in targets and first == hand[u]
                hand[u] = (first + n) % 3
            deposits[dest] += 1
            bought.update(paid)
        assert bought == contacts(row["science"], d["chart"])
        sold, arrived = sale_reading(row, d["chart"], d["buyers"])
        assert arrived == [deposits[u] for u in d["buyers"]]
        pred = predictions[name + "/" + cut]
        assert all(a <= n <= b for n, (a, b) in zip(sold, pred["solo"], strict=True))
        assert pred["pair"][0] <= row["pairs"] <= pred["pair"][1]
        print(level, name, cut, "forecast", pred["pair"], "bought", row["pairs"])


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    guide = (
        Path(sys.argv[1]).resolve()
        if len(sys.argv) > 1
        else Path(__file__).resolve().parent.parent
    )
    for level in (3, 202):
        check(guide, level)
        held(guide, level)
