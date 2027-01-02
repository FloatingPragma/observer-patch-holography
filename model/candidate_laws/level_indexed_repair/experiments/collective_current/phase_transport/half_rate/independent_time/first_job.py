"""Measure the two local jobs, then test the continuing signal."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
from itertools import groupby, product
from pathlib import Path
from runpy import run_path
import sys
import json

HERE = Path(__file__).resolve().parent
P = run_path(str(HERE / "passive.py"))
T = run_path(str(HERE / "turn_pair.py"))
CASES = T["CASES"] + T["OTHER"]
JOBS = {
    "1010": ("1010", "0000"),
    "0011": ("0010", "1000"),
    "1100": ("1000", "0010"),
    "0101": ("0000", "1010"),
}
DIGESTS = {
    "first_job": "ee0e420e0ec5edb012cc8400865fd220335666b060f9c9c88245b9038e21194f",
    "outside_job": "ebb47adb563ab4836e28564718ee13366f24edc0d26d5c82a4bfa27b6fd9b078",
    "spaced_job": "c0feebe8a6b3e73a7376405f6775885ae5816da29f48d6f4da949daae1868034",
    "own_job": "2fd95c98a919c99fc74546692ca04a22b4d6a6ba8f3ed8299e21819becd373f2",
    "mixed_job": "08284e660c234251f6144f5bcda93fa3d2c29bd237b9d35eb1c94350c493de8e",
    "switch_job": "5b645bcad4866650e3340cb31b869791a9c168ca3c20b73c2c8f81cd8dfda57b",
}


def acquire(receiver="C", switch=False, spaced=False):
    from copy import deepcopy
    from dataclasses import replace

    ex = run_path(str(HERE / "passive_run.py"))
    pay = ex["LAB"]["PAY"]
    openings = ex["openings"]()
    result = []
    for level, rev in [(202, False)] if switch else T["PANELS"]:
        if spaced and level != 202:
            continue
        base, nodes, ring, shifts, _ = ex["prepare"](level, rev)
        for flip in (False,) if switch else (False, True):
            chart, at = P["layout"](level, flip)
            u, c, x, h = ring[:4]
            mixed = receiver in ("mixed", "own")
            if receiver == "S":
                c = at[1941]
            members = [u, c] + [
                v for q in (u, c) for v in chart[q][0] if v not in (u, c)
            ]
            assert len(set(members)) == len(members) == 6
            p, s = at[2045], at[1941]
            if mixed:
                members = list(
                    dict.fromkeys(
                        [u, s, c] + [v for q in (u, s, c) for v in chart[q][0]]
                    )
                )

            def prepare(i, plan):
                amounts, doors = openings[i]
                local = [(k + j) % 3 for k, j in zip(doors, shifts, strict=True)]
                start = ex["FULL"]["launch"](base, nodes, ring, amounts, local)
                priority = start.a.priority[:, ::-1] if flip else start.a.priority
                bank = type(start)(
                    replace(
                        start.a,
                        sources=[],
                        mask=0 * start.a.mask,
                        priority=priority.copy(),
                    )
                )
                for letter in plan:
                    if not letter.isdigit():
                        continue
                    while bank.credit[nodes[x]] < 3 * int(letter):
                        assert not bank.settled
                        bank.advance(limit=1, reverse=rev)
                    assert bank.credit[nodes[x]] == 3 * int(letter)
                    for q in (x,) if "a" in plan else (x, h):
                        pay(bank, nodes[q])
                return bank

            def ask(bank, order):
                tickets = []
                for v in order:
                    ticket = pay(bank, nodes[v])
                    if ticket:
                        ticket = list(map(int, ticket))
                        assert ticket[0] == v and ticket[1] in members
                    tickets.append(ticket)
                return tickets

            def until(bank, n, v):
                code = 3 + chart[u][1].index(v)

                def count():
                    return bank.words(nodes[u]).tobytes().count(code)

                while count() < n:
                    assert not bank.settled
                    bank.advance(reverse=rev, limit=1)
                assert count() == n, (level, rev, flip, n, v, count())

            def trial(begin, kind):
                bank = deepcopy(begin)
                costs = []

                def pages():
                    return [bank.words(nodes[v]).tobytes().hex() for v in members]

                for n, v in (
                    ((5, p), (6, p))
                    if mixed
                    else ((5, p), (8, p))
                    if spaced
                    else ((5, p), (5, s), (6, p), (6, s))
                ):
                    until(bank, n, v)
                    end = [len(bank.words(nodes[q])) for q in members]
                    if mixed:
                        second = {"S": s, "C": c, "U": u}[kind[len(costs)]]
                        purchases = [ask(bank, (u, second))]
                    elif switch:
                        op = kind[len(costs)]
                        purchases = [ask(bank, {"A": (u, c), "B": (c, u), "-": ()}[op])]
                    elif kind == "free":
                        purchases = [
                            ask(deepcopy(bank), order) for order in ((u, c), (c, u))
                        ]
                    else:
                        purchases = [ask(bank, (u, c) if kind == "UC" else (c, u))]
                    costs.append([end, purchases])
                at6 = pages()
                until(bank, 10, s)
                return costs, at6, pages()

            for i, plan in ([] if switch else [(i, "") for i in range(96)]) + [
                (3, q) for q in T["CASES"] + T["OTHER"]
            ]:
                bank = prepare(i, plan)
                until(bank, 5, p)
                rows = [
                    trial(bank, k)
                    for k in (
                        ("SU", "US", "UU")
                        if receiver == "own"
                        else ("SC", "CS")
                        if mixed
                        else product("-AB", repeat=4)
                        if switch
                        else ("free", "UC", "CU")
                    )
                ]
                result.append([level, rev, flip, i, plan, rows])
            print(level, rev, flip, len(result), flush=True)

    return json.dumps(result, separators=(",", ":")).encode()


def read(name, receiver, *, switch=False, spaced=False):
    raw = decompress((HERE / (name + ".json.gz")).read_bytes())
    assert sha256(raw).hexdigest() == DIGESTS[name]
    if "--native" in sys.argv:
        assert acquire(receiver, switch, spaced) == raw
    records = json.loads(raw)
    keys = [tuple(r[:5]) for r in records]
    if switch:
        assert keys == [(202, False, False, 3, q) for q in CASES]
    else:
        assert keys == [
            (lev, rev, f, i, q)
            for lev, rev in T["PANELS"]
            if not spaced or lev == 202
            for f in (False, True)
            for i, q in [(j, "") for j in range(96)] + [(3, q) for q in CASES]
        ]
    return {tuple(r[:5]): r[5] for r in records}


def clock(w, chart, u, c, p, s):
    # Count named contacts. Extra C-only groups do not advance P or S.
    seq = []
    observed = []
    for incoming, group in groupby(w, lambda q: q >= 3):
        if incoming:
            nodes = [chart[u][1][t - 3] for t in group]
            seq.append(tuple(nodes))
            observed.extend((v, str(int(c in nodes))) for v in nodes if v in (p, s))
    assert [v for v, _ in observed] == [p, s] * 10
    return "".join(b for _, b in observed[8:]), seq


def check_ticket(ticket, actor, chart, working, retained):
    a, b, x, y, d, k = ticket
    assert actor == a and 0 <= x < 3 and 3 <= y < 6
    assert chart[a][0][x] == b and chart[b][1][y - 3] == a
    assert sum(t < 3 for t in working[a]) + 1 == d
    assert sum(t >= 3 for t in working[b]) + 1 == k
    assert working[a].count(x) == working[b].count(y)
    working[a] += bytes([x])
    working[b] += bytes([y])
    if retained:
        assert retained[a].startswith(working[a]) and retained[b].startswith(working[b])


def check_arm(run, chart, actors, second, menu, spaced=False):
    u, c, p, s = actors
    if second is None:
        members = list(
            dict.fromkeys([u, s, c] + [v for q in (u, s, c) for v in chart[q][0]])
        )
    else:
        members = [u, second] + [
            v for q in (u, second) for v in chart[q][0] if v not in (u, second)
        ]

    def pages(lines):
        return {v: bytes.fromhex(w) for v, w in zip(members, lines, strict=True)}

    cuts, early, late = run
    books = pages(late)
    before = pages(early)
    assert all(books[v].startswith(w) for v, w in before.items())
    events = (
        ((5, p), (6, p))
        if second is None
        else ((5, p), (8, p))
        if spaced
        else ((5, p), (5, s), (6, p), (6, s))
    )
    jobs = ""
    prior = dict.fromkeys(members, b"")
    for (n, v), (lengths, attempts), instruction in zip(
        events, cuts, menu, strict=True
    ):
        stop = dict(zip(members, lengths, strict=True))
        start = {k: books[k][:j] for k, j in stop.items()}
        assert all(
            len(start[k]) == j and start[k].startswith(prior[k])
            for k, j in stop.items()
        )
        assert start[u].count(3 + chart[u][1].index(v)) == n
        buyer = {"S": s, "C": c, "U": u}.get(instruction, second)
        instruction = "A" if second is None else instruction
        copy = instruction == "?"
        for act, items in zip("AB" if copy else instruction, attempts, strict=True):
            actors_in_order = {"A": (u, buyer), "B": (buyer, u), "-": ()}[act]
            working = start.copy()
            for actor, ticket in zip(actors_in_order, items, strict=True):
                if ticket:
                    check_ticket(ticket, actor, chart, working, None if copy else books)
            if act == "B":
                assert items[0] is None and items[1]
            elif act == "A":
                assert items[0]
                if buyer == s and items[1]:
                    assert items[0][1] == s and items[1][1] == u and v == p
        prior = start if copy else working
        jobs += str(int(instruction in "A?" and attempts[0][1] is not None))
    assert prior == before
    return books, jobs


def returns(books, chart, u, p, s):
    # Follow each matching directed issue from U to a payer and back to U.
    def partner(a, b):
        x = chart[a][0].index(b)
        y = 3 + chart[b][1].index(a)
        return dict(
            zip(
                [k for k, q in enumerate(books[a]) if q == x],
                [k for k, q in enumerate(books[b]) if q == y],
                strict=True,
            )
        )

    def after(a, b):
        out = {}
        waiting = []
        for i, q in enumerate(books[a]):
            if q >= 3:
                if i and books[a][i - 1] < 3:
                    waiting = []
                waiting.append(i)
            elif chart[a][0][q] == b:
                for k in waiting:
                    out.setdefault(k, i)
        return out

    value = {}
    for a, b in ((p, s), (s, p)):
        source = [i for i, q in enumerate(books[u]) if q == 3 + chart[u][1].index(a)]
        target = [i for i, q in enumerate(books[u]) if q == 3 + chart[u][1].index(b)]
        route = (after(u, b), partner(u, b), after(b, u), partner(b, u))
        for k, r in enumerate(source[6:10], 7):
            if a == s and k == 10:
                continue
            for d in route:
                r = d.get(r)
            value[k, a] = (
                r is not None
                and len(target) > k - 1 + (a == s)
                and r == target[k - 1 + (a == s)]
            )
    return sum(value.values()), len(value)


def check_report(books, chart, u, s, entry, k):
    # The final local decision at S precedes the later comparison in U's book.
    door = chart[s][0].index(u)
    j = books[s].index(door, entry - 1)
    assert j + 1 in (entry, entry + 1)
    assert books[s].count(door, 0, j + 1) == k
    assert books[u].count(3 + chart[u][1].index(s)) == 10


def check_extra(actors, chart, arms, special, word, paid):
    u, c, p, s = actors
    (blank, _), (forward, work), (back, _) = [
        check_arm(r, chart, actors, s, m, True)
        for r, m in zip(special, ("??", "AA", "BB"), strict=True)
    ]
    assert special[0][2] == arms[0][2]
    assert (
        "".join(str(int(forward[s][j - 1] < 3)) for j in (28, 46)) == work == paid[::2]
    )
    assert blank[u] == back[u]
    check_report(forward, chart, u, s, 46, 8)
    assert clock(forward[u], chart, *actors)[0] == (
        "000101001010" if work == "11" else word
    )


def local_work(free, chart, actors):
    u, _, p, s = actors
    # Only U and its directly contacted neighbours. No joint clock.
    sent = Counter()
    events = Counter()
    measured = []
    turns = iter(groupby(free[u], lambda t: t >= 3))
    for incoming, items in turns:
        group = list(items)
        if not incoming:
            for door in group:
                sent[door] += 1
            continue
        senders = [chart[u][1][v - 3] for v in group]
        events.update(senders)
        observe = any(v in senders and events[v] in (5, 6) for v in (p, s))
        if observe:
            next_is_intake, outgoing = next(turns)
            assert not next_is_intake
            jobs = list(outgoing)
            for door in jobs:
                sent[door] += 1
                v = chart[u][0][door]
                assert free[v].count(3 + chart[v][1].index(u)) >= sent[door]
            measured.append(len(jobs))
            if len(measured) == 4:
                break
    return measured


def prediction(report):
    a, b = map(int, report)
    return f"{1 - a}{b}{1 - b}{a}"


def test_own(arms, chart, actors, free, word, level):
    u, c, p, s = actors
    p5, s5, p6, s6 = local_work(free, chart, actors)
    assert {p5, s5, p6, s6} <= {1, 2}
    a, b = 2 - p5, 2 - p6
    assert (s5, s6) == (1 + b, 1 + a)
    assert p5 + p6 + s5 + s6 == 6
    assert prediction(f"{a}{b}") == word[:4]
    for menu, arm in zip(("SU", "US", "UU"), arms, strict=True):
        books, work = check_arm(arm, chart, actors, None, menu)
        code = "".join(
            str(int(bit) ^ (label == "U"))
            for label, bit in zip(menu, work, strict=True)
        )
        assert code == f"{a}{b}"
        if "S" in menu:
            j = menu.index("S")
            assert int(books[s][27 + 6 * j] < 3) == int(code[j])
            if level == 202:
                check_report(books, chart, u, s, 28 + 6 * j, 5 + j)
        new = clock(books[u], chart, *actors)[0]
        assert new[4:] == word[4:]
        assert (books[u] == free[u]) == (menu == "UU" or code != "11")
        if level == 202:
            assert prediction(code) * 2 == new[4:]


def validate():
    passive = P["load"]()
    pulses = T["archive"](2) | T["archive"](3)
    six = run_path(str(HERE / "six_receipts.py"))["six"]
    inside = read("first_job", "C")
    outside = read("outside_job", "S")
    switches = read("switch_job", "S", switch=True)
    spaced = read("spaced_job", "S", spaced=True)
    mixed = read("mixed_job", "mixed")
    own = read("own_job", "own")
    pairs = Counter()
    later = Counter()
    flipped = Counter()
    local = {}
    for level, rev in T["PANELS"]:
        for f in (False, True):
            chart, at = P["layout"](level, f)
            actors = tuple(at[k] for k in (2034, 2039, 2045, 1941))
            u, c, p, s = actors
            refs = list(P["trials"](passive[f"{level}/{int(rev)}/{int(f)}"]))
            counts = Counter()
            misses = masked = 0
            for key, arms in outside.items():
                lev, z, flip, i, plan = key
                if (lev, z, flip) != (level, rev, f):
                    continue
                if plan:
                    ref = {
                        int(k): bytes.fromhex(w)
                        for k, w in pulses[level, rev, f, plan][2].items()
                    }
                else:
                    ref = {k: w.translate(P["STRIP"]) for k, w in refs[i].items()}
                assert set(actors) <= ref.keys()
                word, _ = clock(bytes.fromhex(arms[0][2][0]), chart, *actors)
                bits = word[:4]
                counts[bool(plan), bits] += 1
                if not plan and bits == "0101":
                    masked += int("3" not in six(ref[at[2036]])[0])
                for second, records, target in zip(
                    (c, s), (inside[key], arms), JOBS[bits], strict=True
                ):
                    (free, fresh), (active, paid), (back, _) = [
                        check_arm(r, chart, actors, second, m)
                        for r, m in zip(records, ("????", "AAAA", "BBBB"), strict=True)
                    ]
                    assert all(
                        ref[k].startswith(free[k]) for k in ref.keys() & free.keys()
                    )
                    assert back[u] == free[u]
                    assert fresh == target
                    if second == c and paid != target:
                        assert not plan and bits == "1010" and paid == "1000"
                        misses += 1
                    else:
                        assert paid == target
                assert (
                    "".join(str(int(active[s][j - 1] < 3)) for j in (28, 34))
                    == paid[::2]
                )
                test_own(own[key], chart, actors, free, word, level)
                got, groups = clock(active[u], chart, *actors)
                good, n = returns(active, chart, u, p, s)
                assert n == 7
                later[level, good, bits, got] += 1
                if level == 202:
                    check_extra(actors, chart, arms, spaced[key], word, paid)
                    check_report(active, chart, u, s, 34, 6)
                    assert word == bits * 3 and good == 7
                    assert got == ("0000" + "1010" * 2 if bits == "0101" else word)
                    assert len(groups) == 20 + (bits == "0101")
                    if bits == "0101":
                        assert groups[10] == (c,) or groups[11] == (c,)
                for menu, arm in zip(("SC", "CS"), mixed[key], strict=True):
                    result, work = check_arm(arm, chart, actors, None, menu)
                    new = clock(result[u], chart, *actors)[0]
                    decoded = "".join(
                        str(int(bit) ^ (label != "S"))
                        for label, bit in zip(menu, work, strict=True)
                    )
                    pairs[level, menu, decoded == paid[::2], new[4:] == word[4:]] += 1
                if key in switches:
                    for letters, arm in zip(
                        product("-AB", repeat=4), switches[key], strict=True
                    ):
                        menu = "".join(letters)
                        books, work = check_arm(arm, chart, actors, s, menu)
                        if menu in ("----", "AAAA", "BBBB"):
                            assert (
                                arm[1:]
                                == arms[("----", "AAAA", "BBBB").index(menu)][1:]
                            )
                        new, _ = clock(books[u], chart, *actors)
                        assert work == "".join(
                            x if y == "A" else "0"
                            for x, y in zip(paid, menu, strict=True)
                        )
                        assert new[4:] == ("1010" * 2 if work == "1010" else word[4:])
                        flipped[bits == "0101", work, new[4:] != word[4:]] += 1
                        if plan in ("-", "3", "4", "34"):
                            local.setdefault(menu, []).append(books[s])
            assert counts == {
                (flag, w): (3 if flag else n)
                for flag in (True, False)
                for w, n in zip(JOBS, (37, 3, 2, 54), strict=True)
            }
            assert (misses, masked) == (17, 27)
    assert pairs == {
        (202, "CS", True, True): 324,
        (202, "SC", True, True): 320,
        (5, "SC", True, True): 182,
        (5, "CS", True, True): 162,
        (202, "SC", True, False): 112,
        (202, "CS", False, False): 68,
        (202, "CS", True, False): 40,
        (5, "SC", True, False): 34,
        (5, "CS", False, False): 34,
        (5, "CS", True, False): 20,
    }
    assert flipped == {
        (False, "0000", False): 567,
        (False, "1000", False): 81,
        (False, "0010", False): 81,
        (True, "0000", False): 108,
        (True, "1000", False): 54,
        (True, "0010", False): 54,
        (True, "1010", True): 27,
    }
    assert (
        sum(n for (level, g, _, _), n in later.items() if level == 5 and g == 6) == 44
    )
    assert later[5, 7, "0101", "000010101010"] == 70
    assert sum(n for (_, g, _, _), n in later.items() if g < 6) == 0
    assert len(local) == 81
    for menu, pages in local.items():
        size = min(map(len, pages))
        assert len({page[:size] for page in pages}) == 2 ** (menu[::2].count("A"))
    print(
        "648 U job balances and 3 x 648 follow-ups. Each patch forecast holds on 432/432."
    )
    print("Two S replies change 228/432. Only 27/972 switches change U's later word.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    validate()
