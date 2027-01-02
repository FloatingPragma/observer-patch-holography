"""Compare the same three pulse clocks without assigning a duration to a receipt."""

from collections import defaultdict
from itertools import groupby
from pathlib import Path
from hashlib import sha256
from runpy import run_path

HERE = (
    Path(__file__).resolve().parents[2]
    / "experiments/collective_current/phase_transport/radiated_phase/chronology"
)
q = run_path(str(HERE / "read.py"))
M = q["CLOCKS"]
MID = (62751, 1)
LAUNCH = {65180, 64140, 65171, 65157, 65158}


def network(panel):
    sent, recv = defaultdict(list), defaultdict(list)
    at = defaultdict(list)
    hist = {}
    for u, row in panel.items():
        u = int(u)
        inc = ()
        j = 0
        for o, ww in groupby(bytes.fromhex(row["book"]), lambda b: b % 8 < 3):
            w = tuple(ww)
            if not o:
                j += 1
                inc = w
                for a in w:
                    v = row["payers"][a % 8 - 3]
                    if u in M and v == M[u]:
                        at[u].append((u, j))
                    recv[v, u].append((j, a // 8))
            else:
                hist[u, j] = (inc, w)
                for a in w:
                    sent[u, row["issues"][a % 8]].append((j, a // 8))
    for u in M:
        assert at[u][:9] == [(u, j) for j in range(1, 18, 2)]
    h = defaultdict(list)
    cal = defaultdict(list)
    for u, v in sent.keys() | recv.keys():
        if str(u) not in panel or str(v) not in panel:
            continue
        for (i, a), (j, b) in zip(sent[u, v], recv[u, v], strict=True):
            assert a == b
            if u in LAUNCH or not i or max(i, j) > 17:
                continue
            h[u, i].append(((v, j), 1))
            h[v, j].append(((u, i), -1))
    # One admissible example. Retain the component containing the first middle intake.
    t = {MID: 0}
    todo = [MID]
    for x in todo:
        for y, s in h[x]:
            if y not in t:
                todo.append(y)
            assert t.setdefault(y, t[x] + s) == t[x] + s
            if s == 1:
                cal[x[0], y[0], hist[x]].append((x, y))
    for u in M:
        assert [t[u, j] for j in range(1, 18, 2)] == list(range(0, 33, 4))
        assert all((u, j) in hist for j in range(1, 18, 2))
    return cal, t, hist


def match(cal, other, step):
    # Equal outright delays identify equal differences of dates at their ends.
    g = defaultdict(set)
    for key in set(cal) & set(other):
        for (u, i), (v, j) in cal[key]:
            for (_, r), (_, s) in other[key]:
                g[u, i, r].add((v, j, s))
                g[v, j, s].add((u, i, r))
    start = (*MID, 1 + step)
    seen = {start}
    todo = [start]
    for x in todo:
        for y in g[x] - seen:
            todo.append(y)
            seen.add(y)
    return {(u, i) for u, i, r in seen if r - i == step}


def audit():
    path = HERE / "books.json.gz"
    assert (
        sha256(path.read_bytes()).hexdigest()
        == "6a05aed82d5c7e01ace78cd75bb236c4a8ff90ac1a5d1c76f302b3021e3c71ce"
    )
    trials = q["load"](path)
    blank, t, normal = network(trials["0/blank"])
    assert all(
        len(set(normal[u, i][0])) == len(normal[u, i][0]) == 2
        for u in M
        for i in range(1, 18, 2)
    )
    reached = match(blank, blank, 2)
    assert all((u, i) in reached for u in M for i in range(1, 16, 2))
    calendars = [(blank, t, {})]
    for delay in (0, 1):
        base = trials[f"{delay}/blank"]
        if base != trials["0/blank"]:
            other, dates, words = network(base)
            assert (other, dates) == (blank, t)
            assert all(words[u, i] == normal[u, i] for u in M for i in range(1, 18, 2))
        cal, dates, words = network(trials[f"{delay}/both"])
        seen = match(blank, cal, 0)
        trough = {}
        for d, u in enumerate(M):
            crest = 2 + 2 * d + delay
            answers = []
            for tick in range(1, 10):
                v = (u, 2 * tick - 1)
                payers = {a % 8 for a in words[v][0]}
                assert len(payers) == len(words[v][0])
                answers.append(len(payers) - 2)
                assert (v in seen) == (tick != crest + 1)
                if tick == crest + 1:
                    trough[v] = d + 1
            assert answers == [
                int(j == crest) - int(j == crest + 1) for j in range(1, 10)
            ]
            print(delay, u, answers, "undated tick", crest + 1)
        calendars.append((cal, dates, trough))
    # Two fits in eighths of a passage, perturbing both launches alike.
    for shift in (0, 1):
        costs = {}
        for cal, t, exceptions in calendars:
            times = {v: 8 * a + shift * exceptions.get(v, 0) for v, a in t.items()}
            for u, i in times:
                assert all(
                    times[u, i] < times[u, j]
                    for j in range(i + 1, 18)
                    if (u, j) in times
                )
            for key, edges in cal.items():
                for x, y in edges:
                    c = times[y] - times[x]
                    assert c > 0 and costs.setdefault(key, c) == c


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    audit()
