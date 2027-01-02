"""Exact contrasts for the four free-arrival panels. No fitting to a force or its profile."""

from collections import Counter, defaultdict
from fractions import Fraction as F
import gzip
from hashlib import sha256
from itertools import combinations
from math import lcm, prod
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PRE = run_path(str(HERE / "forecast.py"))
CUT, FRESH = PRE["CUT"], PRE["FRESH"]
R = PRE["R"]
load = R["load"]
prior = run_path(str(FRESH / "read.py"))
KEYS = prior["KEYS"]
BASE = tuple(range(16))
HIGH = (7, 11, 13, 14, 15)
SIGNS = tuple(tuple((-1) ** (i & mask).bit_count() for i in BASE) for mask in HIGH)
MARKERS = PRE["MARKERS"]


def interior(seed, source, sites, sink):
    cuts = list(run_path(str(CUT / "shared/measure.py"))["rims"](sites, sink))
    for k, v in source.items():
        prior["audit_source"](k, v["source"], sites, sink)
    result = []
    for radius in (3, 4, 5):
        counts = prior["analyze_region"](
            source, {k: [] for k in KEYS}, sites, cuts[radius][0]
        )
        if seed == 1524 and radius == 3:
            pairs = [
                tuple(KEYS.index(k) for k in group["members"])
                for group in counts["groupChecks"]
                if len(group["members"]) > 1
            ]
            assert pairs == [(5, 9), (6, 10), (7, 11)]
            assert all(SIGNS[-1][i] == SIGNS[-1][j] for i, j in pairs)
        result.append(tuple(counts["eachPreparationCompletionCount"][k] for k in KEYS))
    return result


def arrivals(seed, src, sites, sink):
    file = HERE / f"{seed}.json.gz"
    assert sha256(gzip.decompress(file.read_bytes())).hexdigest() == PRE["SHA"][seed]
    b = load(file)
    assert set(b["panels"]) == set(KEYS)
    all_ids = set()
    outcomes = defaultdict(list)
    past = defaultdict(list)
    counts = Counter()
    tracked = {}
    for key in KEYS:
        trains = b["panels"][key]
        assert set(map(int, trains)) == {v for row in MARKERS for v in row}
        for shell in MARKERS:
            for u in shell:
                steps = trains[str(u)]
                assert len(steps) == 24
                history = {
                    h: bytes.fromhex(src[key]["source"].get(str(h), "")) for h in shell
                }
                for i, pick in enumerate(steps, 1):
                    assert 0 <= pick < len(b["books"])
                    all_ids.add(pick)
                    word = b["books"][pick]
                    if pick not in tracked:
                        path = R["trace"](word, u, sites, sink)
                        first = {}
                        elapsed = 0
                        for a, v, out in path:
                            if v == u:
                                elapsed += 1
                                for target, event in first.items():
                                    if event[1] is None:
                                        event[1] = elapsed
                            elif v in shell and v not in first:
                                first[v] = [sites[v]["near"].index(a), None]
                        tracked[pick] = u, len(path), first
                    starter, n, first = tracked[pick]
                    assert u == starter
                    counts["journeys"] += 1
                    counts["transfers"] += n
                    for v in shell:
                        if u == v:
                            continue
                        name = u, v, i
                        reading = tuple(first.get(v, [None, None]))
                        outcomes[name].append(reading)
                        past[name].append((history[u], history[v]))
                        counts["visit"] += reading[0] is not None
                        counts["return"] += reading[1] is not None
                    for h in history:
                        history[h] += bytes.fromhex(word.get(str(h), ""))
    assert all_ids == set(range(len(b["books"])))
    assert counts["journeys"] == 3456 and len(outcomes) == 432
    return outcomes, past, counts


def groups(values):
    rows = defaultdict(list)
    assert len(values) == 16
    for i, v in enumerate(values):
        rows[v].append(i)
    return tuple(sorted(tuple(x) for x in rows.values()))


def contrasts(part):
    return [tuple(sum(s[i] for i in block) for s in SIGNS) for block in part]


def null(rows):
    """Integer spanning set for the rational kernel of the comparison."""
    pivot = {}
    for row in rows:
        x = list(map(F, row))
        for j, vec in pivot.items():
            if x[j]:
                x = [a - x[j] * b for a, b in zip(x, vec, strict=True)]
        if any(x):
            k = next(j for j, t in enumerate(x) if t)
            pivot[k] = [y / x[k] for y in x]
    for u in range(5):
        if u in pivot:
            continue
        t = [F(j == u) for j in range(5)]
        for j, v in reversed(pivot.items()):
            t[j] = -sum(a * b for a, b in zip(t, v, strict=True))
        scale = lcm(*(z.denominator for z in t))
        w = tuple(int(a * scale) for a in t)
        assert all(sum(a * b for a, b in zip(w, r, strict=True)) == 0 for r in rows)
        yield w


def weights(direction):
    return [sum(a * s[i] for a, s in zip(direction, SIGNS, strict=True)) for i in BASE]


def ratio(d, ds):
    return prod(F(n) ** (-e) for n, e in zip(d, ds, strict=True))


def invisible(part, d):
    for w in null(contrasts(part)):
        dw = weights(w)
        if ratio(d, dw) != 1:
            assert all(sum(dw[i] for i in block) == 0 for block in part)
            return w
    return None


def train(outcomes):
    return {
        (u, v): list(zip(*(outcomes[u, v, i] for i in range(1, 25)), strict=True))
        for u, v, i in outcomes
        if i == 1
    }


def score(obs, past, d):
    stat = Counter()
    details = {}
    for k, row in obs.items():
        part = groups(row)
        changed = any(r[-1] for r in contrasts(part))
        stat["total"] += 1
        stat["parity"] += changed
        if past:
            match = len(set(past[k])) == 1
            stat["matched"] += match
            stat["both"] += changed and match
        missing = invisible(part, d)
        stat["sufficient"] += missing is None
        details[k] = (changed, missing)
    return dict(stat), details


def experiment(seed):
    geo = load(CUT / "books-202-1500.json.gz")
    sites = {int(k): v for k, v in geo["sites"].items()}
    sink = geo["sink"]
    src = load(FRESH / "books.json.gz")[str(seed)]["arms"]
    d = interior(seed, src, sites, sink)
    assert tuple(ratio(a, SIGNS[-1]) for a in d) == (
        {1520: F(1), 1522: F(1), 1524: F(1, 4), 1525: F(3, 4)}[seed],
        1,
        1,
    )
    obs, past, counts = arrivals(seed, src, sites, sink)
    return d, obs, past, counts


def stripped(words):
    return {k: bytes(w & 231 for w in bytes.fromhex(v)) for k, v in words.items()}


def verdict(trial, mask, sites):
    book = bytes.fromhex(trial["reader"])
    transient = bytes.fromhex(trial["free"]["6"])
    assert book.startswith(transient)
    clock = 0
    onset = None
    for j, w in enumerate(book):
        if w & 7 < 3:
            continue
        clock += 1
        flags = (w >> 3) & 3
        if flags & mask:
            assert j == len(transient)
            assert sites[6]["priority"][(w & 7) - 3] == 17
            close = bytes.fromhex(trial["closing"])
            assert sorted(w & 7 for w in close) == [0, 1, 2]
            (paid,) = [x for x in close if sites[17]["near"][x & 7] == 6]
            assert paid >> 3 == w >> 3
            return onset
        if flags and onset is None:
            onset = clock
    raise AssertionError("No positive closing receipt")


def reports(seed, folder=HERE):
    book = load(folder / f"{seed}.json.gz")
    shots = load(HERE / "closed.json.gz")[str(seed)]
    sources = load(FRESH / "books.json.gz")[str(seed)]["arms"]
    geo = load(CUT / "books-202-1500.json.gz")
    sites = {int(h): v for h, v in geo["sites"].items()}
    # Reserving bits can merge two classes even when stripped paths match.
    # Check both exact partitions with the original payloads still present.
    rims = run_path(str(CUT / "shared/measure.py"))["rims"]
    for depth, (inside, _) in enumerate(rims(sites, geo["sink"])):
        if depth not in (3, 4, 5):
            continue
        for region in (inside, set(sites) - inside):
            homes = [str(h) for h in sorted(region)]

            def partition(rows):
                return groups(
                    [
                        tuple(rows[key]["source"].get(h, "") for h in homes)
                        for key in KEYS
                    ]
                )

            assert partition(shots) == partition(sources)
    flags = []
    for key in KEYS:
        row = shots[key]
        assert stripped(row["source"]) == stripped(sources[key]["source"])
        original = book["books"][book["panels"][key]["6"][0]]
        path = R["trace"](original, 6, sites, geo["sink"])
        expected = None
        seen = False
        ticks = 0
        for _, v, _ in path:
            seen |= v == 42
            if v == 6:
                ticks += 1
                if seen and expected is None:
                    expected = ticks
        for name, mask in (("signal", 2), ("swap", 1), ("silent", 2)):
            trial = row["arms"][name]
            assert stripped(trial["free"]) == stripped(original)
            marked = R["trace"](trial["free"], 6, sites, geo["sink"])
            active = 0
            for u, v, value in marked:
                if u == 42 and name != "silent":
                    active = 3 - mask
                assert (value >> 3) & 3 == active
            assert verdict(trial, mask, sites) == (
                None if name == "silent" else expected
            )
        flags.append(expected)
    return flags


def check():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    # Bit i=0 selects the donor, bits 1..3 select 9,4,6.
    for i, k in enumerate(KEYS):
        assert tuple((i >> j) & 1 for j in range(4)) == prior["signs"](k)[1]
    for s, m in zip(SIGNS, HIGH, strict=True):
        for keep in combinations(range(4), m.bit_count() - 1):
            margins = Counter()
            for i in BASE:
                margins[tuple((i >> j) & 1 for j in keep)] += s[i]
            assert not any(margins.values())
    specs = {
        1520: (2409902, 2020, 912, 228, 0, 42, 18, 18, 14),
        1522: (2655057, 2279, 986, 212, 0, 432, 18, 18, 10),
        1524: (1744604, 1757, 635, 151, 2, 14, 17, 17, 16),
        1525: (1941336, 2140, 903, 196, 0, 3, 18, 18, 7),
    }
    assert sum(x[0] for x in specs.values()) == 8750899
    for seed, expected in specs.items():
        d, obs, past, count = experiment(seed)
        for row in d[1:]:
            assert all(ratio(row, t) == 1 for t in SIGNS)
        one, _ = score(obs, past, d[0])
        all24, _ = score(train(obs), None, d[0])
        assert one["both"] == 0 and all24["total"] == 18
        assert (
            count["transfers"],
            count["visit"],
            count["return"],
            one["parity"],
            one["matched"],
            one["sufficient"],
            all24["parity"],
            all24["sufficient"],
            sum(
                n == 1 + int(r[1] is not None)
                for n, r in zip(d[0], obs[6, 42, 1], strict=True)
            ),
        ) == expected
        marks = reports(seed)
        assert marks == [r[1] for r in obs[6, 42, 1]]
        if seed == 1524:
            names = [
                k
                for k, row in obs.items()
                if len(set(row)) == len(set(zip(row, d[0], strict=True)))
            ]
            assert names == [(6, 42, 1)]
            assert [i for i, m in enumerate(marks) if m is not None] == [
                5,
                6,
                7,
                9,
                10,
                11,
            ]
            assert [m for m in marks if m is not None] == [3, 3, 3, 3, 2, 2]
            assert all(
                n == 1 + int(m is not None) for n, m in zip(d[0], marks, strict=True)
            )
            assert past[6, 42, 1][2] == past[6, 42, 1][5] and marks[2] != marks[5]
            assert (
                sum(s for s, m in zip(SIGNS[-1], marks, strict=True) if m is not None)
                == 2
            )
            assert all(v == 1 for r in d[1:] for v in r)
            for i, k in enumerate(KEYS):
                (a, b, c, e) = prior["signs"](k)[1]
                assert (marks[i] is not None) == bool((a or b) and (c != e))
        if seed == 1525:
            hidden = weights((0, -1, 1, 0, 0))
            assert ratio(d[0], hidden) == 9
            assert all(
                sum(hidden[i] for i in block) == 0 for block in groups(obs[6, 42, 1])
            )
            assert (
                sum(s for s, m in zip(SIGNS[-1], marks, strict=True) if m is not None)
                == -2
            )
        print(seed, dict(count), one, all24, flush=True)


if __name__ == "__main__":
    check()
