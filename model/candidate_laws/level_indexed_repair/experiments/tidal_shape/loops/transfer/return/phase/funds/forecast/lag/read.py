"""Recover intake intervals from matched handoffs, with one book omitted."""

from collections import Counter, defaultdict, deque
from itertools import combinations, product
from math import gcd
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE.parent / "read.py"))
T, S = R["T"], R["S"]
ARMS = R["ARMS"]
PEERS = 27, 31, 71
REF = (31, 46), (46, 31)


def plus(a, b, k=1):
    for link, n in b.items():
        v = a.get(link, 0) + k * n
        if v:
            a[link] = v
        else:
            a.pop(link, None)
    return a


def cancel(a, row, key):
    pivot = row[key]
    coeff = a[key]
    if pivot != 1:
        a = {e: v * pivot for e, v in a.items()}
    return plus(a, row, -coeff), pivot


def admit(a, basis):
    """Integer row elimination. Every row relates two paths with the same ends."""
    assert sum(a.values()) == 0
    while a:
        key = min(a)
        if key not in basis:
            common = gcd(*a.values()) * (1 if a[key] > 0 else -1)
            basis[key] = {e: v // common for e, v in a.items()}
            break
        a, _ = cancel(a, basis[key], key)


def reduce_path(a, basis):
    """Remainder of twice the path minus its signed length times the reference."""
    n = sum(a.values())
    a = {e: 2 * v for e, v in a.items()}
    plus(a, dict.fromkeys(REF, 1), -n)
    scale = 1
    for k, row in basis.items():
        if k in a:
            a, m = cancel(a, row, k)
            scale *= m
    common = gcd(scale, *a.values())
    return n, (scale // common, tuple(sorted((e, t // common) for e, t in a.items())))


def groups(books, leading=False):
    """One node per witnessed close. Never use a grant or the opening hand."""
    sent = {}
    received = {}
    immediate = {}
    for u, w in books.items():
        counts = Counter()
        anchor = None
        size = 0
        for i, (incoming, v) in enumerate(w):
            counts[incoming, v] += 1
            j = counts[incoming, v]
            if incoming:
                if i == 0 or not w[i - 1][0]:
                    # A leading block might contain an earlier vacancy payment.
                    anchor = (u, i) if i else None
                    size = 0
                if leading and anchor is None and (i + 1 == len(w) or not w[i + 1][0]):
                    anchor = (u, i)
                if anchor is not None:
                    received[v, u, j] = anchor
            else:
                sent[u, v, j] = i
                size += 1
                if anchor and size <= 3:
                    immediate[u, v, j] = anchor
    return sent, immediate, received


def forest(immediate, received):
    """Store a signed path to each intake from an arbitrary connected root."""
    adj = defaultdict(list)
    for e, y in received.items():
        if e not in immediate:
            continue
        x = immediate[e]
        adj[x].append((y, e[:2], 1))
        adj[y].append((x, e[:2], -1))
    root = {}
    paths = {}
    cycles = []
    for first in adj:
        if first in paths:
            continue
        root[first] = first
        paths[first] = {}
        q = deque([first])
        while q:
            x = q.popleft()
            for y, link, sign in adj[x]:
                if y in paths and sign < 0:
                    continue
                a = plus(paths[x].copy(), {link: sign})
                if y in paths:
                    a = plus(a, paths[y], -1)
                    if a:
                        cycles.append(a)
                else:
                    root[y] = first
                    paths[y] = a
                    q.append(y)
    return root, paths, cycles


def setup():
    data = T["read"](HERE.parent / "orders.json.gz")
    old = T["read"](HERE.parents[1] / "fresh.json.gz")
    src = T["read"](HERE.parents[5] / "source.json.gz")
    devices = {a: R["calibrate"](src[a], data[a]["high"]) for a in ARMS}
    basis = {}
    for a, d in devices.items():
        for rec in [data[a]["high"]] + [old[a][f"{n}-{n}"] for n in (4, 7, 8, 10)]:
            w = R["unpack"](d, rec)
            if rec is data[a]["high"]:
                g = {int(v): 12 for v in src[a]["collar"]["grants"]}
            else:
                g = {int(v): 7 for v in src[a]["collar"]["grants"]}
                g[31] = g[50] = next(
                    k for k in (4, 7, 8, 10) if rec is old[a][f"{k}-{k}"]
                )
            replay(d, g, rec)
            _, sent, got = groups(w)
            _, _, rows = forest(sent, got)
            for x in sorted(rows, key=len):
                admit(x, basis)
    return data, devices, dict(sorted(basis.items()))


def reader(books, basis, leading=False):
    """The argument contains no entries at 46, or at most a declared prefix."""
    all_sent, sent, got = groups(books, leading)
    root, path, rows = forest(sent, got)
    assert all(sum(x.values()) == 0 for x in rows)
    if basis is None:
        # No calibration from any other purchase, including the high ones.
        basis = {}
        for x in sorted(rows, key=len):
            admit(x, basis)
        basis = dict(sorted(basis.items()))

    def coordinate(t, edge=None):
        if t not in path:
            return None
        a = path[t]
        if edge:
            a = plus(a.copy(), {edge: 1})
        n, z = reduce_path(a, basis)
        return root[t], n, z

    predictions = {}
    for v in PEERS:
        for j in range(1, 38):
            e = v, 46, j
            if e not in all_sent:
                continue
            predictions[v, j] = coordinate(sent.get(e), (v, 46))
    return predictions, coordinate, got, sent


def contrast(x, y):
    if x is None or y is None:
        return "uncalibrated"
    if x[0] != y[0]:
        return "separate"
    if x[2] != y[2]:
        return "unproved"
    assert (y[1] - x[1]) % 2 == 0
    return (y[1] - x[1]) // 2


def wait(others, reading):
    """Wait in direct rounds at 31 for the first subsequent issue back."""
    w = others[31]
    request = (46, 31, 37)
    _, coord, got, sent = reading
    if request not in got:
        return "absent"
    i = got[request][1]
    count = 0
    for k, (a, v) in enumerate(w):
        if not a and v == 46:
            count += 1
            if k > i:
                end = sent.get((31, 46, count))
                if end == got[request]:
                    return 0, count
                return contrast(coord(got[request]), coord(end)), count
    return "no reply"


def prefix(w):
    cut = groups({46: w[46]})[0].get((46, 31, 37))
    if cut is None:
        return {}
    return {46: w[46][: cut + 1]}


def first(data, devices, basis):
    assert len(basis) == 290
    for arm, d in devices.items():
        w = R["unpack"](d, data[arm]["4-11"])
        others = {u: b for u, b in w.items() if u != 46}
        hidden = reader(others, basis)
        early = reader(others | prefix(w), basis)
        a = arm == ARMS[0]
        assert contrast(hidden[0][27, 37], hidden[0][31, 37]) == (9 if a else -1)
        assert wait(others, hidden) == ("separate", 37)
        assert wait(others, early) == (17 if a else 12, 37)
        for result in hidden, early:
            _, coord, got, sent = result
            lo, mid, end = (
                coord(got[e]) for e in [(46, 31, 37), (50, 31, 32), (14, 31, 37)]
            )
            assert contrast(lo, mid) == (
                "separate" if result is hidden else (7 if a else 6)
            )
            assert contrast(mid, end) == (10 if a else 6)


def replay(d, g, record, reverse=False):
    """Independent settlement after prediction. Supply one lift for the order checks only."""
    roster, start, sink = d
    reserve = {int(v): x[2] - 1 + g.get(int(v), 0) for v, x in start.items()}
    hand = {int(v): x[3] for v, x in start.items()}
    out = defaultdict(list)
    dates = defaultdict(list)
    counts = Counter()
    issues = {}
    arrivals = {}
    loss = idle = turn = 0
    while idle < 2:
        incoming = defaultdict(list)
        idle += 1
        for v in reserve:
            if (turn + v) % 2 != 1:
                continue
            for _ in range(min(3, reserve[v])):
                idle = 0
                u = roster[v][0][hand[v]]
                hand[v] = (hand[v] + 1) % 3
                reserve[v] -= 1
                out[v].append((0, u))
                dates[v].append(turn)
                counts[v, u] += 1
                e = v, u, counts[v, u]
                issues[e] = turn
                if u == sink:
                    loss += 1
                else:
                    incoming[u].append(e)
        for u, inputs in incoming.items():
            for e in sorted(
                inputs,
                key=lambda e: roster[u][1].index(e[0]),
                reverse=reverse and u == 46,
            ):
                reserve[u] += 1
                arrivals[e] = (turn, len(out[u]))
                out[u].append((1, e[0]))
                dates[u].append(turn)
        turn += 1
    assert loss == record["loss"] and all(q <= 0 for q in reserve.values())
    local = {u: tuple(v) for u, v in out.items()}
    rd = dict(roster)
    if reverse:
        rd[46] = roster[46][0], roster[46][1][::-1]
    assert local == R["unpack"]((rd, start, sink), record)
    _, sent, received = groups(local, leading=True)
    for e, (v, j) in received.items():
        assert dates[v][j] == arrivals[e][0]
    for e, (u, i) in sent.items():
        assert dates[u][i] + 1 == issues[e]
    return arrivals, issues


def ordering_test(hidden, arrivals, rev, scores):
    for v, w in combinations(PEERS, 2):
        for i, j in product(range(1, 36), repeat=2):
            e, h = (v, 46, i), (w, 46, j)
            a, b = hidden.get((v, i)), hidden.get((w, j))
            p = contrast(a, b) if (v, i) in hidden and (w, j) in hidden else "missing"
            for label in ("all", "late") if min(i, j) >= 26 else ("all",):
                if isinstance(p, str):
                    scores[label, p] += 1
                    continue
                x, y = arrivals[e], arrivals[h]
                assert y[0] - x[0] == 2 * p
                assert (
                    (x[1] < y[1]) != (rev[e][1] < rev[h][1])
                    if p == 0
                    else (x[1] < y[1]) == (rev[e][1] < rev[h][1]) == (p > 0)
                )
                scores[label, "certified"] += 1
                scores[label, "together"] += p == 0
                scores[label, "control"] += (i < j) == (p > 0) and (i == j) == (p == 0)


def check():
    data, devices, basis = setup()
    first(data, devices, basis)
    trials = T["read"](HERE / "books.json.gz")
    assert set(trials) == {"normal", "reverse"}
    scores = Counter()
    for a, d in devices.items():
        pairs = trials["normal"][a]
        assert (
            set(pairs)
            == set(trials["reverse"][a])
            == {f"{i}-{j}" for i, j in product((4, 7, 9, 11), repeat=2)}
        )
        for label, rec in pairs.items():
            w = R["unpack"](d, rec)
            others = {v: t for v, t in w.items() if v != 46}
            obs = reader(others, basis)
            call = contrast(obs[0].get((27, 37)), obs[0].get((31, 37)))
            blind = wait(others, obs)
            lead = reader(others | prefix(w), basis)
            with_launch = wait(others, lead)
            # No settlement dates, hidden grants or receipt at 46 enter the predictions.
            g = {v: 7 for v in (0, 5, 12, 14, 25, 27, 29, 31, 44, 46, 50, 71)}
            g[71], g[29] = 6, 8
            g[31], g[50] = map(int, label.split("-"))
            normal, issues = replay(d, g, rec)
            rev, other_issues = replay(d, g, trials["reverse"][a][label], True)
            assert issues == other_issues
            ordering_test(obs[0], normal, rev, scores)
            e, h = (27, 46, 37), (31, 46, 37)
            if e not in normal or h not in normal:
                scores["37", "missing"] += 1
            elif isinstance(call, str):
                scores["37", call] += 1
            else:
                assert normal[h][0] - normal[e][0] == 2 * call
                assert (
                    (normal[e][1] < normal[h][1]) != (rev[e][1] < rev[h][1])
                    if call == 0
                    else (normal[e][1] < normal[h][1])
                    == (rev[e][1] < rev[h][1])
                    == (call > 0)
                )
                scores["37", "matched"] += 1
                scores["37", "tie"] += call == 0
            for tag, estimate in (("blind", blind), ("prefix", with_launch)):
                if isinstance(estimate, str):
                    scores[tag, estimate] += 1
                else:
                    phase, n = estimate
                    if isinstance(phase, str):
                        scores[tag, phase] += 1
                    else:
                        a0 = normal[46, 31, 37][0]
                        b0 = issues[31, 46, n]
                        assert b0 - a0 - 1 == 2 * phase
                        scores[tag, "priced"] += 1
                        scores[tag, "nonzero"] += phase > 0
    for tag, row in (
        ("all", (84814, 76773, 2009, 17720, 12008, 3058)),
        ("late", (4065, 2373, 101, 1566, 3408, 561)),
    ):
        assert (
            tuple(
                scores[tag, k]
                for k in (
                    "certified",
                    "control",
                    "together",
                    "uncalibrated",
                    "missing",
                    "separate",
                )
            )
            == row
        )
    assert tuple(
        scores["37", k]
        for k in ("matched", "missing", "uncalibrated", "separate", "tie")
    ) == (8, 10, 8, 6, 0)
    for tag, row in (("blind", (18, 9, 3)), ("prefix", (21, 12, 0))):
        assert tuple(scores[tag, k] for k in ("priced", "nonzero", "separate")) == row
        assert scores[tag, "absent"] == 8 and scores[tag, "no reply"] == 3
    print(scores)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
