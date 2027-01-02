"""Rebuild payments, grants and ancestry from the two pilot preparations."""

from collections import Counter, defaultdict
from itertools import groupby
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
T = run_path(str(HERE / "twelve.py"))
A = run_path(str(HERE / "acquire_two_pilots.py"))
Y, B = 6118, 6369
FILES = {
    "two_pilots": "65a832ab4bd30964511a8e5cd689c32c388135de11db22c8c639f986ec84292d",
    "joint_report": "caf5bb79e3310dadb71b53754be2a11b8fbd795f40fbb16e7031a878522e037e",
    "launch": "c490ce805ba42b84359844a22a7c6e8134381892a777f5aaf30b8714fde87aed",
}


def load(name):
    data = T["LOAD"](name + ".json.gz", FILES[name])
    assert len(data) == 2
    return data


def decode(links, u, rev):
    return sorted((v for v in links[u] if v in links), reverse=bool(rev))


def simulate(links, start, lane, rev, spec, case, both, gate=False):
    # Track the largest posting at Y in the payment past of each event.
    # A send sees earlier local postings. An intake additionally sees that send.
    _, K, route, _ = spec
    n, h, j, drive = case
    op = start.copy()
    jobs = Counter()
    delayed = gate and h == 6114
    if not delayed:
        jobs[K] = n
    if h:
        jobs[h] = 1
    need = {}
    if h:
        need[B] = (Y, 1, 2)
    if j and (drive or both):
        need[Y] = (None, j, 1 if both else 2)
    if j:
        for u, v in zip(route, route[1:-1]):
            if both and not drive and v != 5873:
                continue
            second = v in (5873, 5632) if both else (v == 5877 and j == 4)
            need[v] = (u, 1 + second, 2)

    sent = defaultdict(list)
    line = defaultdict(list)
    inbox = Counter()
    cuts = []
    last = Counter()
    while jobs:
        incoming = defaultdict(list)
        for u in list(jobs):
            if u % 2 != lane:
                continue
            count = min(3, jobs[u])
            jobs[u] -= count
            if not jobs[u]:
                del jobs[u]
            for _ in range(count):
                k = op[u]
                op[u] = (k + 1) % 3
                v = links[u][k]
                line[u].append(248 + k)
                if u == Y:
                    last[u] = len(line[u])
                if v in links:
                    assert v % 2 != lane
                    incoming[v].append((u, last[u]))
        for v in sorted(incoming):
            order = decode(links, v, rev)
            for u, prior in sorted(incoming[v], reverse=bool(rev)):
                line[v].append(251 + order.index(u))
                last[v] = len(line[v]) if v == Y else max(last[v], prior)
                sent[v].append((u, prior))
                inbox[v, u] += 1
                jobs[v] += 1
            if delayed and v == 5873 and inbox[v, 6114]:
                jobs[K] += n
                delayed = False
            if v in need:
                src, req, amount = need[v]
                count = inbox[v, src] if src else len(sent[v])
                if count >= req:
                    cuts.append([v, len(line[v])])
                    jobs[v] += amount
                    del need[v]
        lane ^= 1
    assert not delayed and not need
    return cuts, [[u, bytes(x).hex()] for u, x in sorted(line.items())], sent


def clock(w, links, rev, spec, arrivals):
    _, K, route, limit = spec
    P = route[-1]
    slots = decode(links, P, rev)
    marks = {}
    tick = 0
    fields = []
    i = 0
    for receipt, group in groupby(w, lambda x: x >= 251):
        if not receipt:
            continue
        packet = [slots[x - 251] for x in group]
        assert packet.count(K) == 1
        tick += 1
        for u in packet:
            assert arrivals[i][0] == u
            if u == route[-2]:
                marks[tick] = arrivals[i][1]
            if tick <= limit:
                fields.append(u)
            i += 1
        if tick == limit + 1:
            break
    assert tick > limit and w[-1] < 251
    return marks, fields


def review(links, start, lane, rev, spec, both, rows, refs, gate=False):
    _, K, route, limit = spec
    P = route[-1]
    answer = {}
    cases = list(A["trials"](both))
    for case, rec in zip(cases, rows, strict=True):
        n, h, j, drive = case
        assert rec[:4] == list(case)
        cuts, report, words = rec[4:7]
        actual, posts, sent = simulate(links, start, lane, rev, spec, case, both, gate)
        assert actual == cuts and posts == words, case
        w = bytes.fromhex(dict(words)[P])
        marks, fields = clock(w, links, rev, spec, sent[P])
        if both:
            assert [x[0] for x in rec[7]] == fields
            assert all(len(x) == 14 and x[1] == 31 for x in rec[7])
        if not h:
            assert not report
            base = set(marks)
            continue
        count = j or 3
        assert len(report) == count and [x[0] for x in report] == [
            u for u, _ in sent[Y][:count]
        ]
        ref = refs[rev, h, 2]
        assert report[: len(ref)] == ref[:count]
        y = bytes.fromhex(dict(words)[Y])
        assert all((x >= 251) == (i % 2 == 0) for i, x in enumerate(y[: 2 * count - 1]))
        stop = 2 * count - 1
        if both:
            assert max(y[stop : stop + 2]) < 251
            end = next(t for t in range(stop + 2, len(y)) if y[t] < 251)
            votes = [decode(links, Y, rev)[x - 251] for x in y[stop + 2 : end]]
            assert 5873 in votes and (B in votes) == (j == 4)
        new = sorted(set(marks) - base)
        if not j or (both and not drive):
            assert not new or new[0] > limit
            continue
        arrived = next((t for t in marks if marks[t] >= stop), None)
        assert arrived, (case, marks, base)
        key = (h, j)
        data = (new[0], arrived, marks[new[0]], marks[arrived], int(arrived in base))
        assert data == answer.setdefault(key, data)
        if both and h == 5873 and j == 4:
            target = w, rec[7]
        if both and h == 6114 and j == 3:
            assert ((w, rec[7]) == target) == (arrived in (12, 16))
    data = list(answer.values())
    if not both:
        offset = 2 * int(P == 6134)
        assert len(data) == 7
        assert data == [
            (t + offset, t + offset, k, k, 0)
            for t, k in [(4, 4), (7, 5), (8, 6), (10, 10), (4, 4), (9, 5), (10, 6)]
        ]
    elif P == 6108:
        assert data == [
            (10, 10, 7, 7, 0),
            (12, 12, 8, 8, 0),
            (12, 12, 7, 7, 0),
            (13, 14, 0, 8, 0),
        ]
    else:
        assert P == 6100
        late = lane and not gate
        assert data == [(14, 14, 7, 7, 0), (16, 16, 8, 8, 0)] + (
            [(17, 17, 7, 7, 0), (18, 19, 0, 8, 1)]
            if late
            else [(16, 16, 7, 7, 0), (18, 18, 8, 8, 0)]
        )
    if not rev:
        print(
            P,
            "first side",
            lane,
            "receipt gate",
            gate,
            "first marks",
            [x[0] for x in data],
            "first descendants",
            [x[1] for x in data],
        )


def check():
    refs = T["read"]()
    links, initial, _ = T["setup"]()
    for both, name in enumerate(("two_pilots", "joint_report")):
        specs = A["TOGETHER"] if both else A["APPARATUS"]
        for rev, panel in enumerate(load(name)):
            for spec, (u, path, rows) in zip(specs, panel, strict=True):
                assert u == spec[0]
                primer, changes = T["T"]["walk"](links, initial, u)
                assert path == primer
                lane = 1 - path[-1] % 2
                review(links, initial | changes, lane, rev, spec, both, rows, refs)
                if both and u == 5383:
                    launch(links, initial | changes, rev, spec, rows, refs)


def launch(links, start, rev, spec, original, refs):
    two = load("launch")[rev]
    assert len(two) == 2
    assert A["sha256"]((HERE / "LAUNCH_PLAN.md").read_bytes()).hexdigest() == (
        "5b9293d2f9bed92e1b16fbcf92b44264fb17eb4a6b58612007f165b112fbfd96"
    )
    assert links[5873][start[5873]] == Y and links[Y][start[Y]] == 5873
    assert links[6114][start[6114]] == 5873
    assert not {6398, 6179} & {u for row in original for u, w in row[6]}
    assert two[1][1][:18] == original
    assert two[0][1][18:] == two[1][1][18:]
    assert two[0][1][18:] == two[0][1][5:9] + two[0][1][14:18]
    for off in (0, 9):
        assert two[0][1][off : off + 5] == two[1][1][off : off + 5]
    for u in (6398, 6179):
        assert links[u][start[u]] not in links
        start[u] = (start[u] + 1) % 3
    for lane, (cross, rows) in enumerate(two):
        assert len(rows) == 26
        assert [r[:4] for r in rows[:18]] == [list(x) for x in A["trials"](True)]
        y = bytes.fromhex(dict(cross)[Y])
        assert bytes.fromhex(dict(cross)[5873])[0] == (
            251 + decode(links, 5873, rev).index(Y) if not lane else 248 + start[5873]
        )
        assert y[0] == (248 if not lane else 251 + decode(links, Y, rev).index(5873))
        for gate in (False, True):
            use = rows[:5] + rows[18:22] + rows[9:14] + rows[22:] if gate else rows[:18]
            review(links, start, lane, rev, spec, True, use, refs, gate)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    check()
