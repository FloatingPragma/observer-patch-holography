"""Cross-check first arrivals from payment books, then read the independent clocks."""

from bisect import bisect_right
from collections import Counter, deque
from hashlib import sha256
from itertools import combinations, permutations
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
LOAD = run_path(str(HERE.parents[1] / "read.py"))["archive"]
PROJECT = run_path(str(HERE.parents[1] / "route.py"))["project"]
PINS = {
    "replies": "1d05ae343361abe71e27f084b487f0e9fbce6eddab4c5593f01a4dabb36dca3f",
    "balanced": "62d53af1519d4f3eb2bdb3859b4c6033c5f7af0b5c9ecb9b8e29cc07d104af46",
    "radar": "18db0145ccad9260ef3e9e7f480e2afe5f2fd4aff9b900562d5db7113eaef7e5",
}
ABC = (492, 1838, 1026)
STEPS = (0, 1, 3, 7)
STAR = (492, 368, 826, 2174)
SHORT = ((368, 334), (826, 814), (2174, 2146))
STATIONS = STAR + tuple(v for _, v in SHORT)


def load(name):
    raw = (HERE / f"{name}.json.gz").read_bytes()
    assert sha256(raw).hexdigest() == PINS[name]
    return json.loads(gzip.decompress(raw))


def difference(dates):
    return tuple(n-dates[0] for n in dates)


def affine(dates):
    """Two anchors and two reserved readings. A tie cannot set a positive rate."""
    return dates[0] < dates[1] and difference(dates) == tuple(
        i*(dates[1]-dates[0]) for i in STEPS)


def distances(sites, u):
    dist = {u: 0}
    todo = deque([u])
    while todo:
        h = todo.popleft()
        for v in sites[h][0]:
            if v in sites and v not in dist:
                dist[v] = dist[h]+1
                todo.append(v)
    assert dist.keys() == sites.keys()
    return dist


def expected(sites, dist, h, start=0):
    """First incoming credit on the full train, including the first echo at the writer."""
    priority = [u for u in sites[h][1] if u in sites]
    d = dist[h]
    slot = next(i for i, u in enumerate(priority, 1) if dist[u] == (d-1 if d else 1))
    return (start+((d or 2)-1)//2)*len(priority)+slot


def train(sites, control):
    """Check all issue triples in local order including the shortened control."""
    missing = Counter()
    failures = {}
    for h, (near, priority, text) in sites.items():
        absent = near.count(2560)
        missing[h % 2] += absent
        assert priority.count(-1) == absent
        word = bytes.fromhex(text)
        i = 0
        for turn in range(1, 129):
            if turn > 1 or h % 2:
                if word[i:i+3-absent] != bytes(range(3, 6-absent)):
                    failures[h] = (turn, "intake")
                    break
                i += 3-absent
            if sorted(word[i:i+3]) != [0, 1, 2]:
                failures[h] = (turn, "issue")
                break
            i += 3
    assert missing == {0: 15, 1: 15}
    assert failures == ({1310: (128, "issue"), 1305: (128, "intake")} if control else {})


def inputs(sites):
    """Index by local credit. Count an intake only when a subsequent issue closes it."""
    result = {}
    for h, (_, _, text) in sites.items():
        tape = bytes.fromhex(text)
        assert max(tape) <= 5
        end = max(i for i, op in enumerate(tape) if op < 3)
        cuts, dates = [0], [0]
        n = 0
        for i, op in enumerate(tape[:end]):
            if op >= 3:
                n += int(i == 0 or tape[i-1] < 3)
                cuts.append(i+1)
                dates.append(n)
        result[h] = cuts, dates
    return result


def send(links, source, cut):
    """First marked payment over the realized contact order, even back at the writer."""
    todo = deque([(source, cut)])
    best = {}
    while todo:
        h, start = todo.popleft()
        for v, offers, landings in links[h]:
            j = bisect_right(offers, start)
            if j < len(offers) and (v not in best or landings[j] < best[v]):
                best[v] = landings[j]
                if v != source:
                    todo.append((v, best[v][0]))
    return {h: credit for h, (_, credit) in best.items()}


def signals(sites, links, index, a, b, at):
    """Use only the two instrument rules and masked payment journals."""
    question = send(links, a, index[a][0][at])
    replies = [send(links, b, index[b][0][question[b]+3*j]) for j in STEPS]
    return {h: [question[h], *(r[h] for r in replies)] for h in sites}


def local(sites, arm, prediction):
    """Match the observed bit positions to the independently routed credits."""
    for key, raw in arm["words"].items():
        h = int(key)
        word = bytes.fromhex(raw)
        assert bytes(op & 7 for op in word) == bytes.fromhex(sites[h][2])
        arrivals = [op >> 3 for op in word if (op & 7) >= 3]
        for j, at in enumerate(prediction[h]):
            assert at == next(i for i, mark in enumerate(arrivals, 1) if mark & (1 << j))


def clock(site):
    """Matchable issues and receipts on each contact, indexed by direction and occurrence."""
    near, order, text = site
    word = bytes.fromhex(text)
    full, sent, got = set(), {v: [] for v in near}, {p: [] for p in order}
    i, count = 0, 0
    while i < len(word):
        j = i
        while j < len(word) and word[j] >= 3:
            j += 1
        if j > i:
            count += 1
            if word[i:j] == bytes((3, 4, 5)):
                full.add(count)
            for op in word[i:j]:
                got[order[op-3]].append(count)
        i = j
        while i < len(word) and word[i] < 3:
            sent[near[word[i]]].append(count if count in full and i < j+3 else None)
            i += 1
    return full, sent, got


def returns(sites, h):
    """For every intake number, list neighbours with a closed full return."""
    full, sent, got = clock(sites[h])
    by_start = {k: set() for k in full if k+1 in full}
    for v in sent:
        if v not in sites:
            continue
        middle, replies, heard = clock(sites[v])
        home = set(zip(replies[h], got[v]))
        for k, j in zip(sent[v], heard[h]):
            if k in by_start and j in middle and (j, k+1) in home:
                by_start[k].add(v)
    return by_start


def coverage(choices, start, end):
    """Report both moving and fixed choices. A single intake spans no interval."""
    assert end > start
    pairs = [choices.get(i, set()) for i in range(start, end)]
    return all(pairs), len(set.intersection(*pairs))


def panels(row):
    sites = {int(h): page for h, page in row["contacts"].items()}
    assert len(sites) == 2550
    return sites, inputs(sites), PROJECT(sites)


def count_trials(rows, balanced):
    settings = [(s, f) for s in (1477, 31091) for f in (False, True)]
    if balanced:
        settings.append((1477, False))
    assert [(r["seed"], r["reverse"]) for r in rows] == settings
    result = Counter()
    archive = {tuple(key): books for key, _, _, books in LOAD()}
    for i, row in enumerate(rows):
        sites, index, links = panels(row)
        single = i == 4
        if balanced:
            assert row["control"] == single
            train(sites, single)
        else:
            old = archive.get((row["seed"], 1, row["reverse"]))
            if old:
                assert old.keys() == sites.keys()
                for h, (near, priority, text) in old.items():
                    assert sites[h][:2] == [near, priority]
                    assert bytes.fromhex(sites[h][2]).startswith(bytes(x & 7 for x in bytes.fromhex(text)))
        clocks = {h: returns(sites, h) for h in ABC}
        dist = {h: distances(sites, h) for h in ABC}
        roles = [ABC] if single else list(permutations(ABC))
        assert set(row["arms"]) == {f"{a}/{b}" for a, b, _ in roles}
        for a, b, c in roles:
            arm = row["arms"][f"{a}/{b}"]
            assert set(arm["words"]) == set(map(str, ABC))
            forecast = signals(sites, links, index, a, b, 0)
            assert [forecast[h] for h in sorted(sites)] == arm["firsts"]
            local(sites, arm, forecast)
            assert dist[a][b] == dist[b][c] == 28
            birth = forecast[b][0]
            dates = [index[b][1][birth+3*j] for j in STEPS]
            assert difference(dates) == STEPS
            result["writer", coverage(clocks[b], dates[0], dates[-1])] += 1
            for h, marks in forecast.items():
                if balanced:
                    assert marks == [expected(sites, dist[a], h)] + [
                        expected(sites, dist[b], h, 14+j) for j in STEPS]
                if h == b:
                    continue
                tag = "pair" if h in ABC else "other"
                credits = marks[1:]
                groups = [index[h][1][k] for k in credits]
                if h in ABC:
                    result["clock", coverage(clocks[h], groups[0], groups[-1])] += 1
                for unit, values, rate in (("credits", credits, 3), ("intakes", groups, 1)):
                    result[tag, unit, "all"] += 1
                    result[tag, unit, "shift"] += difference(values) == tuple(rate*j for j in STEPS)
                    result[tag, unit, "affine"] += affine(values)
                    result[tag, unit, "merge"] += len(set(values)) < 4
    return result


def receipt_clocks(site, end):
    """Contact counts through a closed intake. No comparison at a global date."""
    _, priority, body = site
    word = bytes.fromhex(body)
    clocks = Counter()
    seen = 0
    for i, op in enumerate(word):
        if op >= 3:
            if not i or word[i-1] < 3:
                seen += 1
            clocks[priority[op-3]] += 1
        elif seen == end:
            return clocks
    raise AssertionError("Open endpoint")


def payloads(sites, words, h):
    """Check both copies of every retained ticket on each instrument contact."""
    for v in sites[h][0]:
        assert v in sites
        for a, b in ((h, v), (v, h)):
            door = sites[a][0].index(b)
            slot = sites[b][1].index(a)+3
            send = [w >> 3 for w in bytes.fromhex(words[str(a)]) if w % 8 == door]
            hear = [w >> 3 for w in bytes.fromhex(words[str(b)]) if w % 8 == slot]
            n = min(len(send), len(hear))
            assert n and send[:n] == hear[:n]


def radar(rows):
    assert [(s["seed"], s["reverse"], s["at"], s["balanced"]) for s in rows] == [
        (1477, False, 15, False), (1477, False, 15, True), (31091, True, 87, True)]
    results = []
    for row in rows:
        sites, index, links = panels(row)
        at = row["at"]
        dist = {h: distances(sites, h) for h in STATIONS}
        pairs = tuple(combinations(STAR, 2)) + SHORT
        turns = {h: returns(sites, h) for h in STATIONS}
        for u, v in SHORT:
            assert v == min(k for k in sites if dist[u][k] == 2 and 2560 not in sites[k][0])
        assert all(dist[492][u] == 14 for u in STAR[1:])
        assert all(dist[u][v] == 28 for u, v in combinations(STAR[1:], 2))
        summary, ranges = Counter(), {}
        assert set(row["arms"]) == {f"{a}/{b}" for pair in pairs for a, b in permutations(pair)}
        for key, arm in row["arms"].items():
            a, b = map(int, key.split("/"))
            d = dist[a][b]
            forecast = signals(sites, links, index, a, b, at)
            local(sites, arm, forecast)
            for h in (a, b):
                payloads(sites, arm["words"], h)
            start = index[a][1][at]
            birth = forecast[b][0]
            enabled = [index[b][1][birth+3*j] for j in STEPS]
            received = [index[a][1][credit] for credit in forecast[a][1:]]
            dates = tuple(x-start for x in received)
            aim = tuple(d+j for j in STEPS)
            summary["start"] += start == at//3
            summary["prompt"] += dates[0] == d
            summary["all"] += dates == aim
            summary["reply"] += difference(enabled) == STEPS
            covered, count = coverage(turns[a], start, received[-1])
            summary["two_clocks"] += covered and count >= 2
            summary["three_clocks"] += count == 3
            if row["balanced"]:
                assert at == start*3 and dates == aim
                assert tuple(t-start for t in enabled) == tuple(d//2+j for j in STEPS)
                assert affine(received) and affine(enabled)
                # 273, next to 368, has only two working inputs. Keep the
                # three-input return criterion and count the two other paths.
                assert covered and count == (2 if a == 368 else 3)
                assert coverage(turns[b], enabled[0], enabled[-1]) == (True, 2 if b == 368 else 3)
                for t in received:
                    counts = receipt_clocks(sites[a], t) - receipt_clocks(sites[a], start)
                    assert counts == {v: t-start for v in sites[a][0]}
            ranges[a, b] = dates[0]
        if row["balanced"]:
            assert all(ranges[u, v] == ranges[v, u] == dist[u][v] for u, v in pairs)
        results.append((dict(summary), ranges))
    return results


def trace(row):
    """Trace the second reply from 1310 to 492, testing both firsts on every leg."""
    sites, index, links = panels(row)
    marks = signals(sites, links, index, 492, 1838, 0)
    route = (1310, 1305, 1292, 467, 470, 465, 488, 495, 492)
    legs = []
    for u, v in zip(route, route[1:]):
        offers, landings = next((o, l) for h, o, l in links[u] if h == v)
        x, y = marks[u][1:3]
        cuts, dates = index[u]
        i, j = (bisect_right(offers, cuts[k]) for k in (x, y))
        assert i > 0 and landings[j][1] == marks[v][2]
        legs.append((dates[x], dates[y], offers[i-1], cuts[x], cuts[y], offers[i], offers[j]))
    return legs, [marks[v][1:3] for v in route], marks[1026][1:]


def check():
    ordinary, balanced = load("replies"), load("balanced")
    legs, arrivals, witness = trace(ordinary[0])
    assert legs[0] == (24, 25, 81, 83, 87, 88, 88)
    assert all(x[-2] == x[-1] for x in legs)
    assert arrivals == [[41, 43], [62, 64], [70, 70], [77, 78], [80, 80],
                        [80, 80], [83, 83], [85, 85], [86, 86]]
    assert witness == [83, 89, 92, 104]
    legs, arrivals, witness = trace(balanced[0])
    assert legs[0] == (24, 25, 118, 120, 125, 123, 128)
    assert all(x[-2] < x[-1] for x in legs)
    assert arrivals[-1] == [83, 86] and witness[:2] == [83, 86]

    counts = count_trials(ordinary, False), count_trials(balanced, True)
    for result, n in zip(counts, (24, 25)):
        assert result["writer", (True, 3)] == n and result["clock", (True, 3)] == 2*n
        for tag, size in (("pair", 2), ("other", 2547)):
            for unit in ("credits", "intakes"):
                assert result[tag, unit, "all"] == size*n
    radar_results = radar(load("radar"))
    return counts, [summary for summary, _ in radar_results]


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:]:
        sys.exit("Enable assertions and run without arguments.")
    totals, calls = check()
    for title, table in zip(("Original", "Redistributed including control"), totals):
        print(title)
        for tag in ("pair", "other"):
            for name in ("credits", "intakes"):
                print(tag, name, {key: table[tag, name, key]
                                  for key in ("all", "shift", "affine", "merge")})
    print("Round trips in plan order", calls)
