"""Read the compact journals without the simulator. Every stop is on a local book."""

import argparse
from collections import Counter, defaultdict
from fractions import Fraction
import gzip
import json
from math import log
from pathlib import Path

HERE = Path(__file__).resolve().parent
MODES = ("quiet", "one", "copy", "same", "pair")
STOPS = (64, 96, 130, 160)


def credits(word):
    return sum((b & 7) >= 3 for b in word)


def answers(word):
    fields = []
    for shift in (4, 6):
        hits = [
            (i + 1, (b >> shift) & 3)
            for i, b in enumerate(word)
            if b & 7 >= 3 and (b >> shift) & 3
        ]
        if hits:
            i, symbol = hits[0]
            assert symbol in (1, 2) and all(s == symbol for _, s in hits)
            fields.append((symbol - 1, i, credits(word[:i])))
        else:
            fields.append((None, None, None))
    return fields


def decode(data):
    observations, dates = {}, {}
    prior = json.loads(gzip.decompress((HERE.parent / "native.json.gz").read_bytes()))
    assert set(map(int, data)) == set(range(1499, 1511))
    for seed, rows in data.items():
        assert set(rows) == {"0", "4", "8", "12"}
        for mask, row in rows.items():
            pre = {int(h): bytes.fromhex(w) for h, w in row["before"].items()}
            balances = {h: len(w) - 2 * credits(w) - 3 for h, w in pre.items()}
            x, y = balances[13], 1 - balances[6]
            assert x == 1 - balances[4] and int(mask) == 4 * x + 8 * y
            assert set(row["query"]) == set(MODES)
            assert x in (0, 1) and y in (0, 1)
            doors = bytes.fromhex(row["doorsAtZero"])
            stops = row["atZero"]
            assert len(stops) == 9 and stops[-1] == len(doors)
            assert all(a < b for a, b in zip(stops, stops[1:]))
            key = f"{seed}/{mask}"
            dates[key] = {
                "startEntry": len(pre[0]),
                "startCredit": credits(pre[0]),
                "queryLength": stops[0],
                "authors": {},
                "first": {},
            }
            for mode in MODES:
                books = {
                    int(h): bytes.fromhex(w) for h, w in row["query"][mode].items()
                }
                word = books[0]
                assert bytes(b & 7 for b in word) == doors[: stops[0]]
                for h in (4, 13, 6):
                    assert books[h] and books[h][0] & 7 >= 3 and books[h][0] & 8
                    dates[key]["authors"][h] = [
                        len(pre[h]) + 1,
                        credits(pre[h]) + 1,
                    ]
                if seed in prior:
                    old = prior[seed]["trials"][mask + "/on"]["words"]
                    for h, w in books.items():
                        previous = bytes.fromhex(old.get(str(h), ""))
                        assert bytes(b & 7 for b in w) == bytes(b & 7 for b in previous)
                hits = answers(word)
                allowed = (
                    None if mode == "quiet" else x,
                    {"pair": y, "copy": x, "same": x}.get(mode),
                )
                assert all(a is None or a == v for (a, _, _), v in zip(hits, allowed))
                assert mode != "copy" or hits[0] == hits[1]
                dates[key]["first"][mode] = hits
                observations[int(seed), x, y, mode] = word
    return observations, dates


def error(pairs):
    groups = defaultdict(Counter)
    for reading, target in pairs:
        groups[reading][target] += 1
    wrong = sum(sum(c.values()) - max(c.values()) for c in groups.values())
    return str(Fraction(wrong, len(pairs)))


def slope(rows, t):
    # Sum p' over a reading class first. Normalization cancels the other term.
    mass, rate = Counter(), Counter()
    for key, (x, y) in rows:
        mass[key] += (t if x == y else 1 - t) / 2
        rate[key] += (1 if x == y else -1) / 2
    return -sum(rate[k] * log(p) for k, p in mass.items())


def panel(obs, seedset, stop, mode):
    reports, dated, books = [], [], []
    for (s, x, y, m), w in obs.items():
        if m != mode or s not in seedset:
            continue
        assert len(w) >= stop
        reports.append((tuple(a for a, _, _ in answers(w[:stop])), (x, y)))
        dated.append((tuple(answers(w[:stop])), (x, y)))
        books.append((w[:stop], (x, y)))
    out = {}
    for name, pairs in (("fields", reports), ("dated", dated), ("word", books)):
        out[name] = {
            "errorX": error([(r, xy[0]) for r, xy in pairs]),
            "errorXY": error(pairs),
        }
        if len(seedset) == 1:
            changes = {}
            for t in (0.25, 0.5, 0.75):
                value = slope(pairs, t)
                total = log((1 - t) / t)
                changes[t] = [round(value, 12), round(total - value, 12)]
            out[name]["readAndUnresolvedSlopes"] = changes
    if mode in ("copy", "same"):
        out["misses"] = {}
        for x in (0, 1):
            sample = [r for r, xy in reports if xy[0] == x]
            a = sum(r[0] is None for r in sample)
            b = sum(r[1] is None for r in sample)
            both = sample.count((None, None))
            n = len(sample)
            out["misses"][x] = {
                "n": n,
                "first": a,
                "second": b,
                "both": both,
                "product": str(Fraction(a * b, n * n)),
                "joint": str(Fraction(both, n)),
            }
    return out


def results():
    data = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    obs, dates = decode(data)
    # Never let a short word announce clearance to the receiver. Use only
    # complete four-placement blocks at that stop, and list all omitted blocks.
    panels = {}
    for k in STOPS:
        short = sorted({s for (s, x, y, m), w in obs.items() if len(w) < k})
        kept = sorted(set(range(1499, 1511)) - set(short))
        held = [s for s in kept if s >= 1502]
        panels[k] = {
            "short": short,
            "held": {m: panel(obs, held, k, m) for m in MODES},
            "individual": {s: {m: panel(obs, [s], k, m) for m in MODES} for s in kept},
        }
    return {"panels": panels, "dates": dates}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Assertions are required")
    report = results()
    path = HERE / "readings.json"
    encoded = json.dumps(report, indent=1) + "\n"
    if args.record:
        path.write_text(encoded)
    else:
        assert json.loads(path.read_text()) == json.loads(encoded)
    for stop, p in report["panels"].items():
        print(stop, "short", p["short"], "same fact", p["held"]["same"]["misses"])
        print(
            {
                m: [r["fields"]["errorXY"], r["word"]["errorXY"]]
                for m, r in p["held"].items()
            }
        )
