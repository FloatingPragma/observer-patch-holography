"""Active prices on local books and a choice deferred past two reports."""

from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE / "acquire_local_bill.py"))
P = run_path(str(HERE / "crossed.py"))
S = P["S"]
D = P["D"]
ENDS = A["ENDS"]
DOUBLES = A["DOUBLES"]
ABCD = A["ABCD"]
DIGEST = "6dc84973e417cf6cc66a4470541f816ce1607e35d72311ec49f9d740391f434c"
DEFERRED = "6a04493cfa0fdbc025eafaf49dc9afea4fb1dda0a675306662647bdb66ffc8ae"


def start(opening, rev, g):
    b = S["W"]["Replay"](opening, rev, 3, 0, 10, 0)
    b.stock.update(zip(A["SITES"], g, strict=True))
    return b


def reading(words, u, j):
    w = S["event"](words, u)
    assert w[0] == 3 and max(w) == 3
    positions = [i for i, c in enumerate(w) if c == 3]
    return positions[j] - positions[j - 1] - 1


def totals(words):
    return tuple(S["event"](words, u).count(k) for u in D for k in range(3))


def payments(b, u):
    return sum(b.words[u].count(k) for k in range(3))


def active(opening, rev, rows):
    base, delta = {}, {}
    for (g, sites, j, q), (setting, cuts, words, marks) in zip(
        A["menu"](), rows, strict=True
    ):
        assert setting == [list(g), list(sites), j, q]
        b = start(opening, rev, g)
        waiting = set(sites)
        log = []
        for _ in range(400):
            if not waiting:
                break
            b.step()
            for k, u in enumerate(ENDS):
                if u in waiting and len(b.raw[k]) == j:
                    b.stock[u] += q
                    log.append([u, len(b.words[u])])
                    waiting.remove(u)
        assert not waiting and cuts == log
        assert b.finish().report() == (words, marks)
        if not sites:
            assert tuple(b.hand.values()) == S["C"]["HAND"]
            base[g] = words, marks
            continue
        old, prev = base[g]
        diff = tuple(x - y for x, y in zip(totals(words), totals(old), strict=True))
        assert diff == delta.setdefault((sites, q), diff)
        increase = tuple(len(x) - len(y) for x, y in zip(marks, prev, strict=True))
        if sites == ENDS:
            a, e = (reading(words, u, 1) for u in ENDS)
            assert increase == (1, 1) and ((a, e) == (4, 4)) == (g[2:] == (0, 0))
            if g in A["CONTROL"]:
                assert (a, e) == ((3, 4), (3, 3), (4, 3))[A["CONTROL"].index(g)]
                assert tuple(map(len, marks)) == (163, 163)
            if g in A["SPECIAL"]:
                assert (a, e) == (4, 3)
        elif j == 1:
            assert sites == (19,) and increase == (int(q >= 2), 0)
            assert reading(words, 19, 1) == min(1 + q, 6 if g in ABCD[::2] else 3)
            assert marks[0][0] == 121
        else:
            assert g in DOUBLES and j in (93, 94)
            u = sites[0]
            if j == 93 and u == 40:
                assert marks[1][93] == 210
                assert prev[1][93] == (210, 213)[DOUBLES.index(g)]
            fourth = j == 94 and DOUBLES.index(g) == ENDS.index(u)
            assert reading(words, u, j) == min(1 + q, 4 if fourth else 3)
    assert len(rows) == 96 and len(base) == 24
    assert all(
        tuple(map(len, base[g][1])) == pair
        for g, pair in zip(
            ABCD, ((156, 156), (156, 468), (156, 180), (156, 180)), strict=True
        )
    )
    assert len({S["event"](base[g][0], 19) for g in ABCD}) == 1
    return base


def fork(opening, rev, rows, base):
    first, shared, *cases, late = rows
    initial = (0, 0, 156, 156)

    def at_cut(steps, snapshot):
        b = start(opening, rev, initial).run(steps)
        assert [list(b.report()), list(b.known.values())] == snapshot
        return b

    f = at_cut(184, first)
    s = at_cut(185, shared)
    assert (len(f.words[23]), len(s.words[8]), len(s.words[23])) == (399, 398, 402)
    assert f.words[23][-1] >= 3 and s.words[8][-1] >= 3
    assert len(f.words[23]) - payments(f, 23) == 123
    assert len(s.words[8]) - payments(s, 8) == 122
    assert f.known[23] == s.known[23] == [210, 213]
    assert s.known[8] == [213, 210]
    assert tuple(map(len, s.raw)) == (92, 93)
    for i, j in ((2, 7), (80, 85)):
        assert s.raw[1].index(121 + i) == j - 1
    # The numbers of directed issues through visits 93 and 94 of the two relays.
    assert (payments(s, 8), payments(s, 23)) == (276, 279)
    s.step()
    assert (payments(s, 8), payments(s, 23)) == (278, 279)
    s.run(2)
    assert (payments(s, 8), payments(s, 23)) == (279, 279)
    for x, (label, words, marks) in zip(range(0, 729, 26), cases, strict=True):
        assert label == x
        g = (0, 0, 156 + x, 884 - x)
        early = start(opening, rev, g)
        assert early.finish().report() == (words, marks)
        assert tuple(early.hand.values()) == S["C"]["HAND"]
        assert tuple(map(len, marks)) == (144 + 6 * x // 13, 480 - 6 * x // 13)
        if g in DOUBLES:
            assert base[g] == (words, marks)
        for together in (False, True):
            b = at_cut(185 if together else 184, shared if together else first)
            b.stock[23] += 728 - x
            if not together:
                b.step()
            b.stock[8] += x
            assert b.finish().report() == (words, marks)
    b = start(opening, rev, initial).run(186)
    assert len(b.words[8]) == 400
    b.stock[8] += 728
    assert b.finish().report() == tuple(late)
    words, marks = base[DOUBLES[1]]
    assert totals(late[0]) == totals(words)
    assert late[1][0] == marks[0] and late[1][1][:95] == marks[1][:95]
    assert (marks[1][95], late[1][1][95]) == (222, 225)
    assert (
        next(
            i
            for i, (v, w) in enumerate(
                zip(S["event"](words, 8), S["event"](late[0], 8), strict=True), 1
            )
            if v != w
        )
        == 401
    )


def predictions():
    factor = Q(480, 144)
    error = (factor - 1) / (factor + 1)
    assert factor == Q(10, 3) and error == Q(7, 13)
    # Attainment of the scalar minimax bound for either error convention.
    assert factor * (1 - error) == 1 + error
    for direction, squared in [(1, Q(81, 1082)), (-1, Q(541, 450))]:
        values = []
        for left, right in ((144, 480), (480, 144)):
            s, d = P["P"]["tallies"](*(left, right)[::direction])
            assert s > 0
            values.append(left * d)
        assert Q(*values) == squared


def check():
    data = P["READ"](HERE / "local_bill.json.gz", DIGEST)
    delayed = P["READ"](HERE / "bill_fork.json.gz", DEFERRED)
    for rev, (key, op, rows), (other, init, cases) in zip(
        (False, True), data, delayed, strict=True
    ):
        assert key == other == [rev, 0, 0, 0, 113, 118] and op == init
        assert op[0] == [121, 122] and tuple(op[2]) == tuple(S["C"]["HAND"])
        assert op[3:] == [1, [u % 2 for u in D]]
        base = active(op, rev, rows)
        fork(op, rev, cases, base)
        print(
            "Reversed",
            rev,
            "96 spending trials, 29 delayed splits and one late control.",
        )
    predictions()
    return True


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
