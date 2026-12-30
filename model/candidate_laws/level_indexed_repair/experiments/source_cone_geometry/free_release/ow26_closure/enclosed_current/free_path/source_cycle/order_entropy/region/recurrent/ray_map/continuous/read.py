"""Decode from the named local notebook only and independently reconcile the held history."""

from collections import Counter, defaultdict
from fractions import Fraction as Q
from math import log
from pathlib import Path
from runpy import run_path
import json

HERE = Path(__file__).resolve().parent
F = run_path(str(HERE / "forecast.py"))
R, REC = F["R"], F["REC"]
WARM = (7, 7, 33, 33, 65, 65)
RAY = run_path(str(HERE.parent / "read.py"))


def local(panel, reading, owner, purchases):
    """Start and finish on the owner's own admitted grants."""
    i = panel["sites"].index(owner)
    raw = bytes.fromhex(reading["books"][i])
    marks = reading["admissions"][i]
    first = WARM.count(owner)
    start, end = marks[first], marks[first + purchases]
    assert raw[start] < 3 and raw[end] < 3
    book = bytearray()
    for j, op in enumerate(F["canonical"](panel, owner, raw[start:end]), start):
        if j in marks:
            book.append(F["MARK"])
        book.append(op)
    return bytes(book)


def reconcile(panel, row, reader, word):
    sites = panel["sites"]
    tape = {u: bytes.fromhex(w) for u, w in zip(sites, row["books"], strict=True)}
    grants = dict(zip(sites, row["admissions"], strict=True))
    pos = dict.fromkeys(sites, 0)
    remaining = {u: set(g) for u, g in grants.items()}
    last = {}
    previous = None
    for i, donor in enumerate((*WARM, *word, reader)):
        # One admitted grant circulates until a numbered collector outlet.
        u = donor
        remaining[u].remove(pos[u])
        while True:
            d = tape[u][pos[u]]
            pos[u] += 1
            assert d < 3 and (u not in last or d == (last[u] + 1) % 3)
            last[u] = d
            v = panel["doors"][str(u)][d]
            if v == panel["sink"]:
                break
            heard = tape[v][pos[v]]
            pos[v] += 1
            assert 3 <= heard < 6 and panel["incoming"][str(v)][heard - 3] == u
            u = v
        if i + 1 == len(WARM):
            assert set(last) == set(sites)
            previous = tuple(last[u] for u in sites)
        if reader == 7 and word == (7,) * 18 and i + 1 == len(WARM) + 18:
            assert previous == tuple(last[u] for u in sites)
    if reader == 0 and word == (0,) * 5:
        assert previous == tuple(last[u] for u in sites)
    assert not any(remaining.values()) and all(pos[u] == len(tape[u]) for u in sites)
    assert row["terminal"] == len(WARM) + len(word) + 1
    return previous


def buckets(codes, labels):
    result = defaultdict(set)
    for s, obs in codes.items():
        result[obs].add(labels[s])
    return result


def one_leaf(panel, records, moves, states):
    sites = panel["sites"]

    def one(s, u):
        w = records["".join(map(str, s))][sites.index(u)]["payment"]["words"]["7"]
        return (bytes([F["MARK"]]) if u == 7 else b"") + bytes.fromhex(w)

    symbols = {(s, u): one(s, u) for s in states for u in sites}
    # Give 7 extra information: even where the other buyer's job ended.
    # Stable finite refinement is an upper bound for arbitrary local adaptive
    # policies using the same known input alphabet and these funding sizes.
    keys = dict.fromkeys(states, 0)
    while True:
        responses = {
            s: tuple((symbols[s, u], keys[moves[s][u]]) for u in (0, 7)) for s in states
        }
        classes = {v: i for i, v in enumerate(dict.fromkeys(responses.values()))}
        refined = {s: classes[w] for s, w in responses.items()}
        if len(set(keys.values())) == len(classes):
            assert all(len(v) == 1 for v in buckets(keys, refined).values())
            break
        keys = refined
    assert len(classes) == 36

    def count(sequence):
        values = set()
        for initial in states:
            data = bytearray()
            s = initial
            for u in sequence:
                data.extend(symbols[s, u])
                s = moves[s][u]
            values.add(bytes(data))
        return len(values)

    for helper in (33, 65):
        for length in range(1, 28):
            starts = [
                n
                for n in range(length)
                if count((7,) * n + (helper,) + (7,) * (length - n - 1)) == 54
            ]
            assert starts == ([11, 16] if length == 27 else [])


def entropy(weights):
    return -sum(float(n) * log(float(n)) for n in weights.values() if n)


def tilt(panel, records, codes, interior):
    signs = {"0000": 1, "2100": 1, "0100": -1, "0220": -1}
    ref = dict.fromkeys(interior, Q(1, 54))
    moved = {s: p + Q(signs.get(s, 0), 108) for s, p in ref.items()}

    def histogram(weights, values):
        result = Counter()
        for s, p in weights.items():
            result[values[s]] += p
        return result

    for i in range(4):
        endpoints = {s: RAY["outlet"](panel, records[s][i]["payment"]) for s in ref}
        assert histogram(ref, endpoints) == histogram(moved, endpoints)
    for mode, table in codes.items():
        x, y = histogram(ref, table), histogram(moved, table)
        assert sum(abs(x[k] - y[k]) for k in x) / 2 == Q(1, 54)
        if mode != "leaf":
            inverse = {code: interior[s] for s, code in table.items()}
            # The interior entropy can be computed from the local outputs alone.
            for w in (ref, moved):
                local_weights = histogram(w, table)
                assert histogram(local_weights, inverse) == histogram(w, interior)
    delta = entropy(histogram(moved, interior)) - entropy(histogram(ref, interior))
    assert abs(delta + 0.00517636) < 1e-8
    return delta


def main():
    forecast = json.loads((HERE / "forecast.json").read_text())
    panels = R["load"](REC.parents[2] / "books.json.gz")
    singles = R["load"](REC / "books.json.gz")
    measured = R["load"](HERE / "books.json.gz")
    assert (
        panels.keys()
        == singles.keys()
        == measured.keys()
        == {"1477/0", "1477/1", "2026/0", "2026/1"}
    )
    for key, panel in panels.items():
        target = {}
        codes = {}
        stages = {}
        for mode, (reader, word) in F["PROGRAMS"].items():
            codes[mode] = {}
            stages[mode] = defaultdict(dict)
            for s, shots in measured[key].items():
                row = shots[mode]
                before = reconcile(panel, row, reader, word)
                assert "".join(str((x + 1) % 3) for x in before) == s
                target[s] = panel["doors"]["0"][before[0]], before[1]
                observed = local(panel, row, reader, word.count(reader))
                assert forecast[mode][s] == observed.hex()
                codes[mode][s] = observed
                if mode in ("leaf", "centre"):
                    for n in range(1, len(word) + 1):
                        stages[mode][n][s] = local(panel, row, reader, n)
            assert codes[mode].keys() == forecast[mode].keys()
        count0 = [len(set(v.values())) for v in stages["centre"].values()]
        assert count0 == [12, 24, 39, 51, 54]
        assert [
            sum(len(group) > 1 for group in buckets(v, target).values())
            for v in stages["centre"].values()
        ] == [5, 6, 4, 1, 0]
        own = {s: a == 7 for s, (a, b) in target.items()}
        for n, c in stages["leaf"].items():
            crossing = all(len(v) == 1 for v in buckets(c, own).values())
            assert crossing == (n >= 15)
        leaf_class = Counter(codes["leaf"].values())
        assert Counter(leaf_class.values()) == {1: 18, 2: 18}
        recipient = {s: t for s, (t, d) in target.items()}
        mixed = [v for v in buckets(codes["leaf"], recipient).values() if len(v) > 1]
        assert len(mixed) == 6 and all(v == {33, 65} for v in mixed)
        assert all(
            len(v) == 1 for v in buckets(stages["centre"][1], recipient).values()
        )
        assert all(len(set(codes[m].values())) == 54 for m in ("centre", "sibling"))
        for mode, want in (("centre", 54), ("leaf", 36), ("sibling", 54)):
            assert (
                len({w.replace(bytes([F["MARK"]]), b"") for w in codes[mode].values()})
                == want
            )
        for mode in codes:
            assert (
                len(set(codes[mode][s] for s in ("0000", "2100", "0100", "0220"))) == 4
            )
        diff = tilt(panel, singles[key], codes, target)
        if key == "1477/0":
            moves, _ = R["transitions"](panel, singles[key])
            states, _ = R["partition"](panel, moves)
            one_leaf(panel, singles[key], moves, states)
        print(
            key,
            "centre",
            count0,
            "leaf",
            len(leaf_class),
            "with one sibling grant",
            len(set(codes["sibling"].values())),
            "interior entropy difference",
            diff,
        )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
