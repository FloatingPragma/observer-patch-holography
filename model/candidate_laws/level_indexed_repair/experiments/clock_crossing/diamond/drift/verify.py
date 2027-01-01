"""Reconstruct arrival reports by matching tickets, without simulator clocks."""

from fractions import Fraction
from gzip import decompress
from hashlib import sha256
from itertools import combinations, pairwise, product
import json
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
M = run_path(str(HERE / "mount.py"))
D = run_path(str(HERE.parent / "read.py"))
GO, BACK = M["GO"], M["BACK"]
SHA = {
    4: "b399d2951f8650d33127699674eb3fecb48f66b0c0fd515613833ada45f21d39",
    202: "c00ab38012e9e2862c4a4cc5edd411bebc8d1c67774f7a0a213d6e31089adc79",
}
K = 25


def load(level):
    raw = decompress((HERE / f"level{level}.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == SHA[level]
    return json.loads(raw)


def unpack(data):
    graph, slots, marks = {}, {}, {}
    for key, (doors, row, raw) in data["books"].items():
        u = int(key)
        graph[u] = doors
        slots[u] = [v for v in row if v >= 0]
        degree = len(slots[u])
        word = bytes.fromhex(raw)
        width = 3 + degree
        assert 1 <= degree <= 3 and len(word) == K*width
        assert row == slots[u] + [-1]*(3-degree)
        first = word[degree if u % 2 else 0] % 8
        assert first < 3
        send = [(first+j) % 3 for j in range(3)]
        take = list(range(3, width))
        block = bytes(take + send if u % 2 else send + take)
        assert bytes(x % 8 for x in word) == block*K
        # Each directed contact occurs once per block. Match rank by rank.
        values = bytes(x >> 3 for x in word)
        sent = [values[block.index(j)::width] for j in send]
        assert sent[0] == sent[1] == sent[2]
        marks[u] = sent[0], [values[block.index(j)::width] for j in take]
    for u, adj in graph.items():
        assert sorted(slots[u]) == sorted(v for v in adj if v != data["sink"])
        assert len(set(slots[u])) == len(slots[u])
        for v, received in zip(slots[u], marks[u][1], strict=True):
            assert (v-u) % 2 and u in graph[v]
            assert received == marks[v][0]
    return graph, slots


def trace(slots, panel, monitors):
    # A bit per close, one field per named even station. Only ordinals
    # already matched in unpack() are used. Sinks cannot return a mark.
    shifts = {u: K*i for i, u in enumerate(sorted(set(panel.values())))}
    assert all(not u % 2 and len(slots[u]) == 3 for u in shifts)
    save = {v: [] for v in shifts.keys() | set(monitors)}
    past = dict.fromkeys(slots, 0)
    lanes = [[u for u in slots if u % 2 == lane] for lane in (1, 0)]
    for k in range(K):
        for lane in lanes:
            for u in lane:
                # The odd register receives before issuing, the even after.
                for v in slots[u]:
                    past[u] |= past[v]
                if u in shifts:
                    past[u] |= 1 << (shifts[u]+k)
                if u in save:
                    save[u].append(past[u])

    def latest(source, receiver, close):
        mask = (save[receiver][close-1] >> shifts[source]) & ((1 << K)-1)
        assert mask & (mask+1) == 0
        return mask.bit_length()
    return latest


def appointment(k):
    return 2+2*k


def threshold(i, j, motion):
    """Solve H(p + vt) <= t exactly. The unit is a close."""
    x = M["PANEL"][j][0] - M["PANEL"][i][0]
    y = M["PANEL"][j][1] - M["PANEL"][i][1]
    return max(Fraction(2*s*z, 2-s*w) for s in (-1, 1)
               for z, w in ((x, motion), (y, 0), (x+y, motion)))


def survey(panel, latest, motion):
    def site(i, k):
        return M["at"](i, k if motion == 1 else 11-k if motion == -1 else 0)

    times = {(i, j): threshold(i, j, motion) for i, j in product(range(3), repeat=2)}
    answers = {}
    for (i, j), (k, h) in product(product(range(3), repeat=2), combinations(range(12), 2)):
        start, stop = site(i, k), site(j, h)
        gap = M["norm"]((stop[0]-start[0], stop[1]-start[1]))
        value = latest(panel[start], panel[stop], appointment(h))
        assert value == max(0, appointment(h)-gap)
        arrived = value >= appointment(k)
        assert arrived == (times[i, j] <= appointment(h)-appointment(k))
        answers[(i, k), (j, h)] = arrived

    for path, want in ((GO, True), (BACK, False)):
        if motion == -1:
            path = [(i, 11-k) for i, k in reversed(path)]
        if motion:
            for a, b in pairwise(path):
                assert answers[a, b] == want
                u, v = panel[site(*a)], panel[site(*b)]
                credit = appointment(a[1])
                assert latest(u, v, appointment(b[1])-1) == credit - 2 + int(want)
                assert latest(u, v, appointment(b[1])) == credit - int(not want)
                assert latest(u, v, appointment(b[1])+1) == credit + int(want)
    assert len(answers) == 594
    return tuple(answers.values())


def retrace(data, panel, latest):
    # Independent backward scan of individual issue and receipt positions.
    book = D["R"]["Books"](data)
    for path in (GO, BACK):
        for start, end in pairwise(path):
            src, dst = panel[M["at"](*start)], panel[M["at"](*end)]
            close = appointment(end[1])
            for n in (close-1, close, close+1):
                assert book.past(dst, 3*n).get(src, 0) == 3*latest(src, dst, n)


def monitors(reports, slots, links, latest):
    expected = []
    for src, dst in links:
        distance = M["distance"](slots, [src])
        peer = min(v for v in slots[dst] if distance[v] == distance[dst]-1)
        expected.append((src, dst, peer))
    assert len(reports) == len(expected)
    evidence = []
    for (src, dst, peer, _, report), triple in zip(reports, expected, strict=True):
        assert (src, dst, peer) == triple
        g = len(slots[peer])
        assert len(report) == K*g
        for n in range(1, K+1):
            credit = report[g*n-1]
            assert credit == 3*latest(src, peer, n) == 3*latest(src, dst, n)
            evidence.append(credit)
    return evidence


def read(data, level, rev):
    assert data["law"] == "level_indexed_repair/0.1"
    assert data["options"] == dict(level=level, seed=61725, stock=1, placement=1,
                                   reverse_priority=rev)
    graph, slots = unpack(data)
    assert len(graph) == {4: 10200, 202: 6426}[level]
    funds = sum(1 + 25*(3-len(row)) if u % 2 else 4 + 24*(3-len(row))
                for u, row in slots.items())
    assert funds == data["funds"]
    *frame, panel = M["layout"](D["neighbourhood"](graph))
    assert set(panel.values()) == set(map(int, data["names"]))
    peers = [r[2] for r in data["reports"]]
    latest = trace(slots, panel, peers)
    answers = tuple(survey(panel, latest, v) for v in (1, 0, -1))
    retrace(data, panel, latest)
    if not rev:
        links = [(panel[M["at"](*a)], panel[M["at"](*b)])
                 for path in (GO, BACK) for a, b in pairwise(path)]
        assert len(monitors(data["reports"], slots, links, latest)) == 150
    else:
        assert not peers
    return graph, slots, frame, answers


def check():
    for level in SHA:
        left, right = load(level)
        g, slots, frame, answers = read(left, level, False)
        other, flipped, basis, control = read(right, level, True)
        assert left["names"] == right["names"]
        assert other == g and frame == basis and control == answers
        assert all(flipped[u] == slots[u][::-1] for u in slots)
        totals = [sum(a) for a in answers]
        assert totals == [417, 450, 417]
        print(level, frame, totals, "150 native monitor comparisons")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
