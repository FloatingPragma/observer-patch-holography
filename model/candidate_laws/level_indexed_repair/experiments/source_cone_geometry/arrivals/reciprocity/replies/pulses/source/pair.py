"""What can two groups infer from late phases and a single earlier report?"""

from collections import Counter, defaultdict
import gzip
from hashlib import sha256
from itertools import combinations, combinations_with_replacement, product
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
S = run_path(str(HERE / "read.py"))
G, R, W = (S[k] for k in ("G", "R", "WEIGHT"))
MENU = {s: sum(W[h] for h in s)
        for n in range(3) for s in combinations_with_replacement(G["PATHS"][-1], n)}
STARTS = range(213, 357)
PIN = "73d9499bc7aeac4d97e7a2c6ac957a7f14beac8c82a456cc65ac9d641aad8400"


def load():
    data = (HERE / "pair.json.gz").read_bytes()
    assert sha256(data).hexdigest() == PIN
    rows = json.loads(gzip.decompress(data))
    assert [(r["seed"], r["reverse"], r["control"]) for r in rows] == list(
        product((50311, 51647), (False, True), (False, True)))
    return rows


def early(books, shared):
    for got, _ in R["blocks"](books, 516, True):
        if 519 in got:
            assert got[519] == (519, 516, 1)
            assert all(t in shared for t in got.values())
            return 541 in got
    raise AssertionError("Missing intake at 516")


def candidates(phases, control, bit=None, coarse=None):
    """The two supplements are tested separately. The late reader sees no dates."""
    three, eight, final = phases
    for extra, weight in MENU.items():
        date = (final+weight) % 144
        if (date % 3, date % 8) != (three, eight):
            continue
        if bit is not None and bit != (control or 541 in extra or 542 in extra):
            continue
        if coarse is None or date//24 == coarse:
            yield extra, date


def graph(counts):
    """Check all six mutually confusable dates in each residue class."""
    edges = Counter()
    for dates in counts.values():
        assert 1 <= len(dates) <= 2 and len(dates) == len(set(dates))
        edges.update(combinations(sorted(dates), 2))
    assert set(edges) == {(i, j) for i in range(144) for j in range(i+24, 144, 24)}
    assert len(edges) == 360 and sum(edges.values()) == 432


def check():
    scores = Counter()
    for row in load():
        control = row["control"]
        doors = {int(h): p[0] for h, p in row["roster"].items()}
        tables = [defaultdict(list) for _ in G["ROUTES"]]
        for trial in row["trials"]:
            books, shared = R["tickets"]({"contacts": row["roster"]}, trial)
            hands = {h: doors[h].index(next(t[1] for t in books[h] if t[0] == h))
                     for path in G["PATHS"] for h in path}
            assert hands[542] == 1 and hands[541] == int(not control)
            zero = S["calibrate"](doors, hands)
            bit = early(books, shared)
            panels = []
            for route, group, counts in zip(G["ROUTES"], G["TERMINALS"], tables):
                panel = list(S["observe"](route, group, zero, books, shared, 366, STARTS))
                panels.append(panel)
                # The alternative six-valued instrument retains its own count.
                stamps = [t[2] for t in books[route[0]] if t[:2] == (route[1], route[0])]
                assert len(panel) == len(STARTS) and len(stamps) >= STARTS.stop-1
                for k, p in zip(STARTS, panel):
                    coarse = stamps[k-1] % 144 // 24
                    late = list(candidates(p, control))
                    report = list(candidates(p, control, bit=bit))
                    dated = list(candidates(p, control, coarse=coarse))
                    # The enrolment key and true reference count enter scoring only.
                    x = tuple(trial["extra"])
                    assert p == (k % 3, k % 8, (k-MENU[x]) % 144)
                    target = (x, k % 144)
                    assert target in late and dated == [target]
                    assert bit == (control or 541 in x or 542 in x)
                    assert report == (late if control else [target])
                    counts[p].append(target[1])
                    label = "control" if control else "commissioned"
                    scores[label] += 1
                    scores[label+"_late_ties"] += int(len(late) > 1)
                    scores[label+"_remaining"] += int(len(report) > 1)
            assert panels[0] == panels[1]
        assert [tuple(t["extra"]) for t in row["trials"]] == list(MENU)
        for counts in tables:
            graph(counts)
    return dict(scores)


if __name__ == "__main__":
    if not __debug__:
        sys.exit("Enable assertions.")
    print(check())
