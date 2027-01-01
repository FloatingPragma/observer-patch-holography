"""Inspect payment words, pages, and local credit reports without the native engine."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
QDIR = HERE.parents[1]
R = run_path(str(QDIR / "read.py"))
match = run_path(str(QDIR / "after/request/check.py"))["match"]
DIGEST = {
    "books4": "0d6189a325a6d85b58c61396e52ae0ba24b9550d672f1e31463ff117fd7d8844",
    "books5": "a9ed7b0cd43c87881a6810f8b66c7d4069e751188ac1293c714e6e16fa4d6781",
    "books6": "14e029fa4ac44a1009a9c00f6e6b115d28aaf9a53d4022119fce78d91e72364d",
    "passive": "b27e21ef2a782d3820bc7f76dab496fbc1397cb7d97bcaaa9a7a562e9db4268e",
}


def read(name):
    raw = decompress((HERE / (name + ".json.gz")).read_bytes())
    assert sha256(raw).hexdigest() == DIGEST[name]
    return json.loads(raw)


def indices(word):
    return [i for i, x in enumerate(word) if x % 8 >= 3]


def directions(word, credit):
    return tuple(x % 8 for x in word[: indices(word)[credit - 1] + 1])


def sign(x):
    assert x // 8 in (3, 5, 7)
    return -1 if x // 8 == 7 else 1


def observe(word, page, front, date):
    # Only the first return station's own records enter this detector.
    second = word[indices(word)[1]]
    assert second // 8 in (3, 7)
    pair = 1 if second // 8 == 3 or not page else -1
    if len(front) < date:
        return None
    assert front[date - 1] in (0, 1)
    return pair * (-1 if front[date - 1] else 1)


def marks(words, origin, target, source):
    """Maxima propagate on actual deliveries. Source's own counter increments there."""
    memo = {}

    def stamp(u, i):
        if i < 0:
            return 0
        if (u, i) not in memo:
            z = stamp(u, i - 1)
            if (u, i) in source:
                z = z + 1 if u == origin else max(z, stamp(*source[u, i]))
            memo[u, i] = z
        return memo[u, i]

    return [stamp(target, i) for i in indices(words[target])]


def pools(results, tagged):
    """Balanced mixtures of either Z or M. Full equal-prior optimum."""
    for f in (0, 1):
        laws = []
        for a in (0, 1 if f else 4):
            laws.append(
                Counter(
                    results[f"{v}{t}{f}"][tagged]
                    for minus in (0, 1)
                    for v, t in R["Q"]["enroll"](a, minus)
                )
            )
        assert (laws[0] | laws[1]).total() == (80 if tagged == "first" else 64)


def phase(fronts, at, old, straight):
    # Fixed straight apparatus. Change the first writer instructions,
    # matching every U sign and keeping the calibrated gate relay fixed.
    balance = 2 * list(R["Q"]["enroll"](1)) + list(R["Q"]["enroll"](0))
    for f in (0, 1):
        hits = count = reference = 0
        for v, t in balance:
            w = R["Q"]["rotate"](v) if f else v
            tag = f"{w}{t}0"
            hits += fronts[tag][at - 1] == 1
            count += straight[tag] == 1
            reference += old[w, t, 0][0] == 1
        assert (reference, count, hits) == (48, 48 + 24 * f, 48)


def audit(archive, books, passive, old):
    width = archive["mount"][0]
    assert archive["mount"] == books["mount"] == passive["mount"]
    cells = archive["cells"]
    j = archive["root"]
    chart = {int(k): v for k, v in books["chart"].items()}
    e, r = passive["source"], passive["receiver"]
    assert (e, r) == (cells[2]["e0"], chart[j][0][0])
    start = {c[k]: m for c in cells for k, (_, m, _) in R["D"]["template"]().items()}
    assert sum(books["grants"].values()) == (30 if width == 4 else 40)
    dates = (14, 11, 22) if width == 4 else (19, 15, 17)
    maps = [{} for _ in dates]
    # Eight probes, all U signs positive. Each variation changes V only.
    for bit, credit in enumerate(dates):
        for v in range(8):
            w = bytes.fromhex(books["books"][f"{v}00"]["first"][str(j)])
            key = directions(w, credit)
            assert maps[bit].setdefault(key, (v >> bit) & 1) == (v >> bit) & 1
    results = {}
    counts = None
    fronts = {}
    straight = {}
    for tag, _, turn in R["Q"]["programs"]():
        frames = books["books"][tag]
        results[tag] = {}
        before = archive["records"][tag + "0"]
        forecast = old[tuple(map(int, tag))]
        for mode in ("first", "second", "none"):
            words = {int(k): bytes.fromhex(w) for k, w in frames[mode].items()}
            assert all(
                words.get(int(k), b"").startswith(bytes.fromhex(w))
                for k, w in before.items()
            )
            src, pages = match(words, chart, start)
            totals = {u: Counter(x % 8 for x in w) for u, w in words.items()}
            if counts is None:
                counts = totals
            assert totals == counts
            root = words[j]
            results[tag][mode] = root
            send = tuple(
                table[directions(root, c)] for c, table in zip(dates, maps, strict=True)
            )
            # Check against the chosen receipt at each V only after decoding J.
            if mode == "none":
                assert send == (0, 0, 0)
            else:
                for c, b in zip(cells, send, strict=True):
                    y = words[c["v"]]
                    assert b == (sign(y[indices(y)[int(mode == "second")]]) < 0)
            # J identifies the arms by incoming doors, even when order varies.
            by_arm = {
                chart[j][1][root[i] % 8 - 3]: sign(root[i]) for i in indices(root)[:3]
            }
            uu = [by_arm[h] for h in chart[j][0]]
            z = uu[0] * uu[1] * uu[2]
            assert z == forecast[0]
            if mode == "first":
                split = sum(
                    ((x < 0) ^ bool(b)) << i
                    for i, (x, b) in enumerate(zip(uu, send, strict=True))
                )
                assert (
                    tuple(z * (-1) ** ((split & k).bit_count()) for k in range(8))
                    == forecast
                )
            if mode != "none":
                continue
            row = passive["rows"][tag]
            front = marks(words, e, r, src)
            fronts[tag] = front
            local = words[r]
            page = pages[r, indices(local)[1]].get(3)
            assert row["front"] == front and row["page"] == (
                list(page) if page else None
            )
            at = 13 if width == 4 else 14
            assert not any(front[: at - 1])
            if turn:
                assert front[13] == 0
            else:
                assert front[at - 1] == front[13]
                straight[tag] = observe(local, page, front, 14)
                assert straight[tag] == forecast[4]
    for policy in ("first", "second", "none"):
        pools(results, policy)
    phase(fronts, 14, old, straight)
    for v, t in product(range(8), repeat=2):
        assert (
            results[f"{v}{t}0"]["none"] == results[f"{R['Q']['rotate'](v)}{t}0"]["none"]
        )
    print(width, "Active: 896. Passive M: 64. Dates:", dates)
    return maps


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    old = R["check"]()
    original = json.loads(decompress((QDIR / "books.json.gz").read_bytes()))
    for archive, passive in zip(original, read("passive"), strict=True):
        width = archive["mount"][0]
        maps = audit(archive, read(f"books{width}"), passive, old)
        if width == 5:
            frozen = maps
        if width == 6:
            assert maps == frozen
