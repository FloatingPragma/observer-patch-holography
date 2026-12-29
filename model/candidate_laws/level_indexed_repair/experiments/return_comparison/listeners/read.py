"""Read the three-station forecast using only local books and paired reports."""

from bisect import bisect_left
from collections import Counter
import gzip
from itertools import combinations, groupby
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
FORECAST = ((8, 10, 12), (14, 10, 12), (14, 16, 12))
CYCLES = ("forward", "backward")


def load():
    return json.loads(gzip.decompress((HERE / "panels.json.gz").read_bytes()))


def groups(row, exposure):
    """Completed issue groups and their preceding receipts on each site."""
    result = []
    for i, raw in enumerate(exposure["pages"]):
        u = row["sites"][i]
        sent, heard = Counter(), Counter()
        dates, incoming = [], []
        words = bytes.fromhex(raw)
        assert len(words) == 192 and max(words) < 6
        for issuing, block in groupby(words, lambda w: w < 3):
            if issuing:
                tickets = []
                for door in block:
                    v = row["doors"][i][door]
                    sent[v] += 1
                    tickets.append((u, v, sent[v]))
                dates.append((sum(heard.values()), incoming, tickets))
            else:
                incoming = []
                for op in block:
                    v = row["slots"][i][op - 3]
                    heard[v] += 1
                    incoming.append((v, u, heard[v]))
        if words[-1] < 3:
            dates.pop()
        assert len(dates) >= 16
        result.append(dates)
    return result


def events(pages, arm):
    """Return date and link status along 25 successive sites, starting at A."""
    edge = -1 if arm == "forward" else 0
    previous = None
    for j in range(25):
        date, received, sent = pages[j % 6][3 + j // 2]
        ok = (len(received) == len(sent) == 3 and date > 0
              and (j == 0 or previous in received))
        previous = sent[edge]
        yield date, ok


def read(reports, origin, date):
    """One-based receipts. A threshold can be crossed without being reported."""
    assert date > 0
    found = []
    for receiver in reports:
        line = receiver[origin]
        index = bisect_left(line, date)
        assert index < len(line)
        found.append((index + 1, line[index] - date))
    return tuple(zip(*found, strict=True))


def close(raw):
    return tuple(n + n % 2 for n in raw)


def expected(k):
    return tuple(n + 6 * (k // 3) for n in FORECAST[k % 3])


def fixed(pages, reports):
    """Index all 39 dates. Keep every possible origin of each close vector."""
    origins, spans = {}, []
    for i in range(3):
        vectors = []
        for date, _, _ in pages[2*i][3:16]:
            vector = close(read(reports, i, date)[0])
            vectors.append(vector)
            origins.setdefault(vector, set()).add(i)
        for start, stop in combinations(vectors, 2):
            elapsed = [b - a for a, b in zip(start, stop, strict=True)]
            spans.append(max(elapsed) - min(elapsed))
    return origins, spans


def options(origins, lap):
    """All one- and two-site covers, allowing arbitrary switches and dates."""
    vectors = [expected(3*lap + k) for k in range(4)]
    return [s for n in (1, 2) for s in combinations(range(3), n)
            if all(origins.get(v, set()).intersection(s) for v in vectors)]


def assess(row, arm):
    data = row["arms"][arm]
    reports = data["reports"]
    assert len(reports) == 3
    for receiver in reports:
        assert len(receiver) == 3
        for line in receiver:
            assert len(line) == 48 and line == sorted(line) and line[0] >= 0
    pages = groups(row, data)
    origins, spans = fixed(pages, reports)
    result = dict(spans=spans, origins=origins, covers=[options(origins, l) for l in range(4)])
    if arm not in CYCLES:
        return result
    track = list(events(pages, arm))
    actual, excess = zip(*(read(reports, k % 3, date)
                           for k, (date, _) in enumerate(track[::2])), strict=True)
    windows = []
    for lap in range(4):
        k = 3 * lap
        links = all(ok for date, ok in track[2*k:2*k + 7])
        hits = [close(actual[i]) == expected(i) for i in range(k, k + 4)]
        exact = not any(any(errors) for errors in excess[k:k + 4])
        windows.append((links, all(hits), exact))
    return dict(result, track=track, actual=actual, excess=excess, windows=windows)


if __name__ == "__main__":
    rows = load()
    for arm in rows[0]["arms"]:
        tests = [assess(row, arm) for row in rows]
        print(arm, "max spans", Counter(max(t["spans"]) for t in tests),
              "covers", Counter(len(c) for t in tests for c in t["covers"]))
        if arm in CYCLES:
            print(Counter(w for t in tests for w in t["windows"]))
            print(Counter(t["actual"][:4] for t in tests))
            print(Counter(t["excess"][:4] for t in tests))
