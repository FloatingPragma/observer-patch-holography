"""Which endpoint clocks and loop periods are fixed in every calibration?"""

from collections import defaultdict, deque
from fractions import Fraction
from pathlib import Path
from runpy import run_path

L = run_path(str(Path(__file__).with_name("read.py")))
R = L["R"]


def network(roster, basis):
    def equal(path):
        return L["reduce_path"](path, basis)[1] == (1, ())

    adj = defaultdict(list)
    edges = {
        (u, v) for u, (near, _) in roster.items() for v in near if v in roster and v < u
    }
    for u, v in sorted(edges):
        if equal({(u, v): 1, (v, u): 1}):
            adj[u].append(v)
            adj[v].append(u)
    tree = {}
    sizes = []
    for start in sorted(adj):
        if start in tree:
            continue
        tree[start] = {}
        seen = {start}
        q = deque([start])
        while q:
            u = q.popleft()
            for v in adj[u]:
                p = L["plus"](tree[u].copy(), {(u, v): 1})
                if v not in tree:
                    tree[v] = p
                    seen.add(v)
                    q.append(v)
                else:
                    # The two paths to v must have identical centered costs.
                    assert equal(L["plus"](p, tree[v], -1))
        sizes.append((len(seen), sum(len(adj[v]) for v in seen) // 2))
        if start == 0:
            assert set([3, 5, 10, 12, 27, 14, 31, 46, 50, 71, 77, 100]) <= seen
    assert len(edges) == 400 and sizes == [(158, 204), (2, 1)]
    print("Connected clocks and edges", sizes)


def sends_last(w):
    _, sent, got = L["groups"](w)
    end = {v: k for k, v in got.items()}
    for i, j, earlier in ((7, 7, 14), (24, 23, 46)):
        left = (31, 14, i)
        right = (31, 46, j)
        assert sent[left] == sent[right]
        assert end[got[left]] == left and end[got[right]] == right
        issues = L["groups"]({31: w[31]})[0]
        assert (issues[left] < issues[right]) == (earlier == 14)


def four_receipts(w, start, first):
    obs = {u: b for u, b in w.items() if u != 46} | L["prefix"](w)
    _, coord, got, sent = L["reader"](obs, None, True)
    entries = R["P"]["log"](w, start, 31)

    def close(k):
        i = next(j for j, (t, a, _, _) in enumerate(entries) if a and t == k)
        assert (31, i) in got.values() and not entries[i + 1][1]
        return coord((31, i))

    indexes = [i for i, (k, a, _, _) in enumerate(entries) if a and 199 <= k <= 206]
    assert indexes == list(range(indexes[0], indexes[0] + 16, 2))
    ticks = [close(k) for k in range(199, 207)]
    gaps = [L["contrast"](u, v) for u, v in zip(ticks, ticks[1:])]
    assert gaps == ([5, 1, 1, 5, 1, 7, 10] if first else [3, 3, 1, 3, 4, 6, 6])
    # The response after 203 on A reaches 46, then 46 immediately pays 31.
    if first:
        assert got[31, 46, 36] == sent[46, 31, 37]
    a, b, c = gaps[3:6] if first else gaps[1:4]
    cross = Fraction((a + b) * (b + c), a * c)
    assert cross == (Fraction(48, 35) if first else Fraction(16, 9))
    # Independent perturbations of all gaps by up to 70% on A or 49% on B.
    q = Fraction(17, 3) if first else Fraction(149, 51)
    assert (1 + q * b / a) * (1 + q * b / c) < 4
    print("31, from receipt 199", gaps, "cross ratio", cross)


def flight_split(d, w, rec, grants, first):
    """Hold every receipt fixed while moving just the two identified issues."""
    incoming, outgoing = L["replay"](d, grants, rec)
    request, reply = (46, 31, 37), (31, 46, 37)
    entries = {u: R["P"]["log"](w, d[1], u) for u in w}
    _, sent, received = L["groups"](w)
    for e, initial, final in ((request, 187, 204), (reply, 206, 190 if first else 189)):
        u, i = sent[e]
        v, j = received[e]
        assert (u, v) == e[:2]
        for k, h, credit in [(u, i, initial), (v, j, final)]:
            assert entries[k][h][:2] == (credit, 1)
            assert not entries[k][h - 1][1] and not entries[k][h + 1][1]
        assert entries[u][i + 1] == (initial, 0, v, 37) and entries[u][i + 2][1]
        assert entries[v][j] == (final, 1, u, 37)
    others = {u: b for u, b in w.items() if u != 46}
    phase, ordinal = L["wait"](others, L["reader"](others | L["prefix"](w), None, True))
    assert (phase, ordinal) == (17 if first else 12, 37)

    # Auxiliary dates only for proving compatibility. The close of a group is
    # its last arrival. Stagger earlier entries by hundredths of a link.
    last = {}
    for e, (turn, j) in incoming.items():
        last[e[1], turn] = max(j, last.get((e[1], turn), j))
    arrival = {
        e: 100 * turn - (last[e[1], turn] - j) for e, (turn, j) in incoming.items()
    }
    assert all(0 <= 100 * incoming[e][0] - t <= 2 for e, t in arrival.items())
    for cost in (1, 99):
        issue = {}
        for u, book in entries.items():
            dates = []
            slot = defaultdict(int)
            for _, inc, v, n in book:
                if inc:
                    dates.append(arrival[v, u, n])
                else:
                    e = u, v, n
                    turn = outgoing[e]
                    slot[turn] += 1
                    assert slot[turn] <= 3
                    offset = 100 - cost if e in (request, reply) else slot[turn]
                    issue[e] = 100 * (turn - 1) + offset
                    dates.append(issue[e])
            assert all(a < b for a, b in zip(dates, dates[1:]))
        assert all(issue[e] < arrival[e] for e in incoming)
        span = arrival[reply] - issue[request]
        waiting = issue[reply] - arrival[request]
        assert 200 * phase < waiting < span < 200 * (phase + 1)
        assert span - waiting == 2 * cost
    print("Reply phase", phase, "rounds. Total flight can take 1% or 99% of a round.")


def check():
    data, devices, basis = L["setup"]()
    network(devices[L["ARMS"][0]][0], basis)
    src = L["T"]["read"](L["HERE"].parents[5] / "source.json.gz")
    for arm, d in devices.items():
        w = R["unpack"](d, data[arm]["4-11"])
        grants = {int(v): 7 for v in src[arm]["collar"]["grants"]}
        grants.update({14: 6, 46: 8, 31: 4, 50: 11})
        flight_split(d, w, data[arm]["4-11"], grants, arm == L["ARMS"][0])
        sends_last(w)
        four_receipts(w, d[1], arm == L["ARMS"][0])


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
