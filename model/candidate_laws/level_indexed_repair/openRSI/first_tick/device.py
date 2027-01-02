"""One autonomous predictor for every 100-bit report at 19."""

from collections import Counter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
SHARP = run_path(str(HERE / "sharp.py"))


def records():
    read = run_path(str(HERE.parent / "clock/threshold/read.py"))
    f = read["F"]
    counts = Counter()
    matched = {}
    for rows in (f["T"]["records"](), f["C"]["records"](), f["U"]["records"](f["T"])):
        for row in rows:
            dates = read["ticks"](row)
            bits = "".join({1: "1", 2: "0"}[b - a] for a, b in zip(dates, dates[1:]))
            assert len(bits) == 100 and bits.index("1") + 1 == 20 + 2 * row[1]
            counts[bits] += 1
            if row[1] == 0:
                priority, _, route, command, spacing, choices = row[:6]
                key = priority, route, command, choices
                log = bytes.fromhex(row[7][0])
                stop = [i + 1 for i, code in enumerate(log) if code == 3][42]
                front = tuple(row[8][0][:43])
                assert stop == 295 and len(front) == 43
                assert ones(bits)[3] == 39 + 2 * spacing
                group = matched.setdefault(key, {})
                assert spacing not in group
                group[spacing] = log[:stop], front
    assert len(matched) == 64
    for group in matched.values():
        assert set(group) == {2, 3, 4} and len(set(group.values())) == 1
    views = Counter(group[2] for group in matched.values())
    assert len(views) == 2
    assert {front[-2]: n for (_, front), n in views.items()} == {40: 48, 41: 16}
    assert counts.total() == 704 and len(counts) == 14
    return counts


def suffixes(words):
    return {w[i:] for w in words for i in range(len(w))}


def leaves(words):
    """In sorted order the next entry suffices to detect a proper extension."""
    rows = sorted(suffixes(words))
    return [
        s for s, t in zip(rows, rows[1:] + [""], strict=True) if not t.startswith(s)
    ]


def machine(words):
    names = leaves(words)

    def start(w):
        return next(i for i, s in enumerate(names) if s.startswith(w))

    # Define the one fixed table, then give the emitter only an initial integer.
    table = [(s[0], start(s[1:])) for s in names]
    for w in words:
        state = start(w)
        for expected in w:
            bit, state = table[state]
            assert bit == expected
    return len(table)


def subsets(counts):
    """Union suffixes and strict prefixes independently over the selected records."""
    names = sorted(counts)
    ids = {s: 1 << i for i, s in enumerate(sorted(suffixes(names)))}
    suffix, prefix = [], []
    for w in names:
        strings = suffixes([w])
        shorter = {s[:i] for s in strings for i in range(1, len(s))}
        suffix.append(sum(ids[s] for s in strings))
        prefix.append(sum(ids.get(s, 0) for s in shorter))
    for mask in range(1, 1 << len(names)):
        a = b = n = 0
        for i, w in enumerate(names):
            if mask >> i & 1:
                a |= suffix[i]
                b |= prefix[i]
                n += counts[w]
        yield (a & ~b).bit_count(), n, mask


def ones(w):
    return tuple(i for i, bit in enumerate(w, 1) if bit == "1")


def frontier(counts):
    """Visit all subfamilies and construct a device at each new coverage maximum."""
    curve = []
    covered = 0
    names = sorted(counts)
    cases = sorted((d, -n, mask) for d, n, mask in subsets(counts))
    assert len(cases) == (1 << 14) - 1
    assert min(d for d, _, mask in cases if mask.bit_count() == 3) == 109
    for d, neg, mask in cases:
        if -neg <= covered:
            continue
        words = [w for i, w in enumerate(names) if mask >> i & 1]
        assert machine(words) == d
        covered = sum(counts[w] for w in words)
        assert covered == -neg
        curve.append((d, covered))
    return curve


def check():
    counts = records()
    sizes = {w: machine([w]) for w in counts}
    assert all(SHARP["complexity"](w) == n for w, n in sizes.items())
    assert (min(sizes.values()), max(sizes.values())) == (48, 81)
    assert len(suffixes(counts)) == 953 and machine(counts) == 458
    # The exactness bound uses disjoint questions on one common device.
    antichain = leaves(counts)
    assert all(not t.startswith(s) for s in antichain for t in antichain if s != t)
    horizons = {
        j: machine({w[:j] for w in counts}) for j in (19, 20, 42, 43, 80, 88, 89, 100)
    }
    assert horizons == {
        19: 1,
        20: 21,
        42: 60,
        43: 99,
        80: 457,
        88: 457,
        89: 458,
        100: 458,
    }
    print("Gaps and required dimensions", horizons)
    groups = Counter(ones(w)[0] for w in counts)
    assert groups == {20: 3, 24: 2, 26: 2, 34: 3, 38: 2, 42: 2}
    assert sorted(ones(w)[:4] for w in counts if ones(w)[0] == 20) == [
        (20, 21, 39, d) for d in (43, 45, 47)
    ]
    pair = [w for w in counts if ones(w)[-1] in (47, 61) and ones(w)[0] in (20, 34)]
    assert sorted(map(ones, pair)) == [(20, 21, 39, 43, 47), (34, 35, 53, 57, 61)]
    assert machine(pair) == 62 and all(counts[w] == 64 for w in pair)
    curve = frontier(counts)
    assert curve == [
        (48, 64),
        (62, 128),
        (109, 192),
        (123, 256),
        (172, 320),
        (186, 384),
        (239, 448),
        (255, 512),
        (306, 528),
        (310, 576),
        (326, 640),
        (377, 656),
        (391, 672),
        (444, 688),
        (458, 704),
    ]
    return curve


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print("Dimension and number of settings reproduced with certainty", check())
