"""Complete local words on displaced groups, with one independent outside payment."""

from collections import Counter
from fractions import Fraction
from math import log2, prod
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE / "displaced_records.py"))
ENV = BASE["FRESH"].parents[1] / "reference/sector/free_arrival/overlap/environment"
RIM = run_path(str(ENV / "rim/read.py"))
KEYS = RIM["KEYS"]
load = RIM["load"]


def collect():
    """Return all ten groups, and books[integer seed, grant key][start][home]."""
    groups, original = BASE["collect"]()
    shared = sorted(set.intersection(*(set(g) for g in groups.values())))
    assert len({tuple(t.get(h, b"") for h in shared) for t in original}) == 256
    panels = load(ENV / "all.json.gz")
    held = load(ENV / "rim/held.json.gz")["books"]
    assert set(panels) == set(map(str, RIM["TRAIN"]))
    assert set(held) == set(map(str, RIM["HELD"]))
    panels.update(held)
    books = {}
    for seed in range(1510, 1526):
        panel = panels.pop(str(seed))
        assert set(panel) == set(KEYS)
        for key in KEYS:
            books[seed, key] = {
                int(start): {int(h): bytes.fromhex(w) for h, w in row.items()}
                for start, row in panel[key].items()
            }
    assert len(books) == 256 and not panels
    starts = set(next(iter(books.values())))
    assert len(starts) == 40 and all(set(rows) == starts for rows in books.values())
    return groups, books


def counters():
    """First outgoing doors just before the independent payment, from earlier issues."""
    sources = load(BASE["FRESH"] / "books.json.gz")
    held = load(ENV / "rim/held.json.gz")["prior"]
    for seed in range(1510, 1526):
        if seed in RIM["HELD"]:
            prior = held[str(seed)]
        else:
            prior = load(ENV.parent / f"prior-{seed}.json.gz")
        opening = {int(h): ((int(w, 16) & 7) + 1) % 3 for h, w in prior.items()}
        for key in KEYS:
            first = opening.copy()
            raw = sources[str(seed)]["arms"][key]["source"]
            for h, word in raw.items():
                h = int(h)
                for entry in bytes.fromhex(word):
                    if entry & 7 < 3:
                        assert first[h] == entry & 7
                        first[h] = (first[h] + 1) % 3
            yield (seed, key), first


def predict(group, arrivals, first, sites):
    """Reorder the excursions by entry home. Absorb every exit."""
    counts = dict.fromkeys(group, 0)
    for h, number in sorted(arrivals.items()):
        for _ in range(number):
            v = h
            while v in counts:
                side = (first[v] + counts[v]) % 3
                counts[v] += 1
                v = sites[v]["near"][side]
    return counts


SLOT = bytes((x & 7) - 3 if 3 <= x & 7 < 6 else 255 for x in range(256))
ISSUE = bytes(1 if x & 7 < 3 else 0 for x in range(256))


def measure(rows, sites, first, groups):
    """Condition on one original setting. All 40 subsequent starts remain possible."""
    inside = set().union(*groups.values())
    signed = []
    received = []
    for start, row in rows.items():
        assert start not in inside
        full = {h: w for h, w in row.items() if h in inside}
        slots = {h: w[::2].translate(SLOT) for h, w in full.items()}
        assert all(
            w
            and len(w) == 2 * len(slots[h])
            and 255 not in slots[h]
            and all(w[1::2].translate(ISSUE))
            for h, w in full.items()
        )
        signed.append(full)
        received.append(slots)

    def price(region):
        # The incoming report is a projection. Check the converse class by class.
        matches = {}
        sizes = Counter()
        for row, slots in zip(signed, received, strict=True):
            full = tuple((h, row[h]) for h in region if h in row)
            word = tuple((h, slots[h]) for h in region if h in slots)
            assert matches.setdefault(word, full) == full
            sizes[word] += 1
        return prod(n**n for n in sizes.values()), len(sizes)

    main = {}
    for c, group in groups.items():
        predictions = set()
        rim = {
            h: [i for i, peer in enumerate(sites[h]["priority"]) if peer not in group]
            for h in group
            if not group.issuperset(sites[h]["priority"])
        }
        for slots in received:
            arrivals = {
                h: sum(slots[h].count(i) for i in outside)
                for h, outside in rim.items()
                if h in slots
            }
            counts = predict(group, arrivals, first, sites)
            assert all(n == len(slots.get(h, b"")) for h, n in counts.items())
            predictions.add(tuple(counts.values()))
        d, n = price(group)
        main[c] = d, n, len(predictions)

    shared = {}
    for c in groups:
        if c != 0:
            union, _ = price(groups[0] | groups[c])
            common, _ = price(groups[0] & groups[c])
            # 2 ** (40 times conditional mutual information, in bits).
            value = Fraction(union * common, main[0][0] * main[c][0])
            assert value >= 1
            shared[c] = value
    return main, shared


def bits(x):
    return log2(x.numerator) - log2(x.denominator)


def check():
    groups, books = collect()
    geo = load(BASE["CUT"] / "books-202-1500.json.gz")
    sites = {int(h): v for h, v in geo["sites"].items()}
    starts = set(next(iter(books.values())))
    cuts = list(
        run_path(str(BASE["CUT"] / "shared/measure.py"))["rims"](sites, geo["sink"])
    )
    assert starts == {b for _, b in cuts[8][1]}
    groups = {c: set(g) for c, g in groups.items() if starts.isdisjoint(g)}
    assert list(groups) == [0, 3, 7, 8, 18]
    assert KEYS == tuple(f"{m}/{d}" for m in range(8) for d in (0, 3))

    data = {
        label: measure(books[label], sites, first, groups)
        for label, first in counters()
    }
    assert set(data) == set(books)
    classes = {
        0: (4343, 3946),
        3: (4654, 4278),
        7: (4603, 4146),
        8: (5072, 4683),
        18: (5072, 4609),
    }
    for c in groups:
        words = sum(row[c][1] for row, _ in data.values())
        counts = sum(row[c][2] for row, _ in data.values())
        assert (words, counts) == classes[c]
        print(c, "full and incoming classes", words, "counts", counts)
        if c == 0:
            continue
        positive = sum(info[c] > 1 for _, info in data.values())
        assert positive == {3: 142, 7: 104, 8: 140, 18: 115}[c]
        contrast = {}
        for (seed, key), (row, _) in data.items():
            sign = 1 if KEYS.index(key) & 2 else -1
            contrast[seed] = (
                contrast.get(seed, 1) * Fraction(row[c][0], row[0][0]) ** sign
            )
        total = prod(contrast.values())
        # The original four openings and their twelve follow-ups were both
        # inspected. This is a stability check, not a prospectively held test.
        early = prod(contrast[seed] for seed in RIM["TRAIN"])
        later = prod(contrast[seed] for seed in RIM["HELD"])
        assert min(contrast.values()) < 1 < total == early * later
        assert later > 1 and (early < 1 if c in (3, 8) else early > 1)
        print(
            c,
            "positive conditional information",
            positive,
            "bits per unit tilt",
            bits(total) / 10240,
            "archive split",
            bits(early) / 2560,
            bits(later) / 7680,
        )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
