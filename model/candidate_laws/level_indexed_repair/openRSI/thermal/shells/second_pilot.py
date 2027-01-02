"""A second use of 6369 on the paid copies at 6118. See SECOND_PILOT.md."""

from collections import Counter, defaultdict
from itertools import pairwise
from pathlib import Path
from json import loads, dumps
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
D = run_path(str(HERE / "second_dial.py"))
Y, B, X, Z, F = 6118, 6369, 5873, 5877, 5403
ABC = (5401, 5403, 5638)
PREDICT = {5636: 0, 5172: 1, 5638: 2}


def read():
    C = run_path(str(HERE / "acquire_second_dial.py"))
    _, links, hand, book, paths, jobs = C["experiments"]()
    load = run_path(str(HERE / "first_response.py"))["load"]
    dial = load("relay_dial.json.gz", D["RELAY"])
    base = load("second_dial.json.gz", D["DIGEST"])
    data = {
        (rev, h, j, e): (before, inputs, after)
        for rev, h, j, e, before, inputs, after in dial
    }
    assert len(data) == len(dial) == 534
    assert [sum(book[u][3:]) for u in (Y, F)] == [69, 151]
    assert {
        h
        for h in jobs
        if h != Y
        and [paths[h][i - 1] for i, u in enumerate(paths[h]) if i and u == Y]
        == [X, Z, B]
    } == set(ABC)
    starts = {u: (hand[u] + sum(row[:3])) % 3 for u, row in book.items()}

    def cut(h):
        p = paths[h]
        return p.index(Y, 1)

    def leg(h):
        p = paths[h]
        return p[cut(h) : len(p) - p[::-1].index(Y)]

    assert leg(5403) == leg(5638) and len(leg(5403)) == 33
    assert [len(leg(h)) for h in ABC] == [27, 33, 33]
    assert sum(book[Z][3:]) == 89
    cases = {}
    for h in jobs:
        p = paths[h]
        c = cut(h)
        if F in p[1:c]:
            q = p.index(F, 1)
            cases[h] = (p[q - 1], p[c - 1], c - q)
    assert len(cases) == 8
    selected = {h for h, (early, payer, lag) in cases.items() if payer == X}
    assert selected == {4949, 5172, *ABC}
    assert [cases[h][2] for h in ABC] == [75, 81, 139]
    for rev in (False, True):
        plain = {h: words[0] for h, words in base[rev]}
        slots = sorted(links[Y], reverse=rev)

        def unpack(h, j=1, e=2):
            return tuple(
                -links[Y][x - 248] if x < 251 else slots[x - 251]
                for x in bytes.fromhex(data[rev, h, j, e][2][0])
            )

        def count(h):
            w = unpack(h)
            assert w.count(-B) >= 2
            i = w.index(-B, w.index(-B) + 1)
            j = w.index(X, i + 1)
            assert B in w[i + 1 : w.index(-Z, i + 1)]
            return sum(v < 0 for v in w[i + 1 : j])

        assert all(count(h) == PREDICT[cases[h][0]] for h in selected)
        assert [count(h) for h in ABC] == [0, 1, 2]
        assert cases[5636][:2] == (5636, Z) and count(5636) == 2
        for h in ABC:
            assert jobs[h] == 3 and plain[h] == plain[5401]
            for j in range(1, 4):
                for e in range(3):
                    before, inputs, after = data[rev, h, j, e]
                    assert (
                        before[0] == plain[h][: 4 * j - 2]
                        and inputs == data[rev, 5401, j, e][1]
                    )
                    assert len(inputs) == j and all(len(z) == 14 for z in inputs)
                    p = paths[h]
                    i = [q for q, u in enumerate(p) if q and u == Y][j - 1]
                    assert (before, after) == D["replay_closed"](
                        links, starts, p, i, C["helper"](links, h, j), e, rev
                    )
                    if (j, e) != (1, 2):
                        assert unpack(5401, j, e) == unpack(5403, j, e)
            w = unpack(h)
            assert w[:9] == unpack(5401)[:9]
            assert w[:3] == (X, -X, -B) and w[3:5] == tuple(sorted((X, B), reverse=rev))
            assert w[5:9] == (-Z, -X, Z, -B)
        assert Counter(unpack(5401)) == Counter(unpack(5403))
        assert unpack(5403)[:11] == unpack(5638)[:11]
    return C, links, starts, paths, data


def proof(links, starts, paths):
    # Reconstruct only the paid prefix through the competing returns.
    def prefix(h):
        p = paths[h]
        return Counter(p[: p.index(Y)])

    extra = prefix(5638) - prefix(5403)
    assert extra == {5638: 3, 5879: 3, 6122: 1, 6124: 1, 5405: 1}
    assert not prefix(5403) - prefix(5638)

    def layers(h, top=0):
        p = prefix(h)
        pos = {u: (starts[u] + p[u]) % 3 for u in links}
        out = []
        active = {Y: 2}
        for j in range(14):
            incoming = defaultdict(list)
            for u, n in active.items():
                assert 1 <= n <= 3
                for _ in range(n):
                    v = links[u][pos[u]]
                    pos[u] = (pos[u] + 1) % 3
                    if v in links:
                        incoming[v].append(u)
            active = {v: len(a) + (2 if j == 0 else 0) for v, a in incoming.items()}
            if j == 7 and top:
                assert incoming[6122] == [Z]
                active[6122] += 1
            out.append({v: sorted(a) for v, a in incoming.items()})
        return out

    a, b, c = map(layers, ABC)
    assert a[5][Y] == [X, B] and b[5][Y] == c[5][Y] == [B]
    assert b[:8] == c[:8]
    assert b[13][Y] == [X, Z] and c[11][Y] == [Z] and c[13][Y] == [X]
    _, edges = D["R"]["LAB"]["extended"](links)
    for row, walk in [
        (b, [Y, Z, 6122, 5879, 6122, Z, 5636, Z, Y]),
        (c, [Y, Z, 6122, Z, 5636, Z, Y]),
    ]:
        for j, (u, v) in enumerate(pairwise(walk), 6):
            assert u in row[j][v] and tuple(sorted((u, v))) in edges
            if v != Y:
                assert row[j][v] == [u]
        assert row[3][Y] == [Z] and row[4][B] == [Y] and row[5][Y] == [B]
        assert tuple(sorted((Y, B))) in edges
        for u in (6124, 5405):
            assert all(u not in q for q in row)
    file = HERE / "second_pilot.json"
    archive = loads(file.read_text())
    assert len(archive) == 8
    for h in ABC[1:]:
        assert (Z, 6122) not in pairwise(paths[h][: paths[h].index(Y)])
    for h in ABC:
        assert prefix(h)[Z] == 1
    assert all(6122 not in r for r in b[:7])
    for (rev, h, extra, books), expected in zip(
        archive,
        ((r, g, k) for r in (False, True) for g in ABC[1:] for k in (0, 1)),
        strict=True,
    ):
        assert (rev, h, extra) == expected
        row = layers(h, extra)
        assert row[:8] == b[:8]
        if extra:
            assert row[11][Y] == [Z] and row[13][Y] == [X]
        for u, word in books:
            paid = prefix(h)
            t = (starts[u] + paid[u]) % 3
            log = []
            for j, arrivals in enumerate(row):
                n = 2 if j == 0 and u == Y else 0
                if j:
                    n = len(row[j - 1].get(u, []))
                    if j == 1 and u in (X, B):
                        n += 2
                    if j == 8 and u == 6122:
                        n += extra
                if n:
                    log.extend(248 + (t + k) % 3 for k in range(n))
                    t = (t + n) % 3
                slots = sorted([v for v in links[u] if v in links], reverse=rev)
                log.extend(
                    251 + slots.index(v)
                    for v in sorted(arrivals.get(u, []), reverse=rev)
                )
            assert bytes(log).hex() == word
        assert [u for u, w in books] == [Y, B, X, Z, 6122, 5879, 5636]
        y = [
            -links[Y][z - 248] if z < 251 else sorted(links[Y], reverse=rev)[z - 251]
            for z in bytes.fromhex(dict(books)[Y])
        ]
        cut = y.index(-B, y.index(-B) + 1)
        assert sum(q < 0 for q in y[cut + 1 : y.index(X, cut + 1)]) == (
            1 if (h, extra) == (5403, 0) else 2
        )
    print("Closed local counts 0, 1, 2. Two later returns take 8 or 6 payments.")


def native(C, links, paths, data, record=False):
    archive = []
    sys.path.insert(0, str(C["LAW"]))
    from opening import prepare
    from engine import Settlement
    from continuation import reserve, advance_reserved

    joint = {732: 8192, 2124: 8192}
    for rev in False, True:
        op = prepare(202, 0, stock=1, seed=1477, reverse_priority=rev)
        assert Y not in (0, op.bea)
        for back in False, True:
            base = reserve(Settlement(op).advance(reverse=back), joint)
            advance_reserved(base, joint, reverse=back)
            begin = base.credit + base.debit
            local = {}
            paid = {}
            zpaid = {}
            for h, extra in ((5401, 0), (5403, 0), (5403, 1), (5638, 0), (5638, 1)):
                a = reserve(base, [h, Y, X, X, B, B] + [6122] * extra)
                advance_reserved(a, [h], limit=0, reverse=back)
                packets = []
                peer = []

                def step(funds=()):
                    packets_by_sender = {
                        u: [
                            u,
                            int(a.mask[u]),
                            *a.known[u].tolist(),
                            *a.page[u].tolist(),
                        ]
                        for u in set(links[Y] + links[Z])
                    }
                    t = int(a.credit[Z] + a.debit[Z])
                    k = int(a.credit[Y] + a.debit[Y])
                    advance_reserved(a, funds, limit=1, reverse=back)
                    for z in a.words(Z)[t:]:
                        if z >= 251:
                            src = sorted(links[Z], reverse=rev)[z - 251]
                            peer.append(packets_by_sender[src])
                    for z in a.words(Y)[k:]:
                        if z >= 251:
                            src = sorted(links[Y], reverse=rev)[z - 251]
                            packets.append(packets_by_sender[src])

                while a.credit[Y] < 70:
                    assert not a.settled
                    step()
                assert a.credit[Y] == 70 and packets == data[rev, h, 1, 2][1]
                p = paths[h]
                first = sorted(links[F], reverse=rev)[
                    next(z for z in a.words(F)[begin[F] :] if z >= 251) - 251
                ]
                assert first == p[p.index(F, 1) - 1]
                marked = (Y, B, X, Z, 6122, 5879, 5636)
                mark = {u: int(a.credit[u] + a.debit[u]) for u in marked}
                for j in range(14):
                    if j == 8 and h != 5401:
                        signal = bytes(a.words(6122)[mark[6122] :])
                        assert signal == bytes(
                            [251 + sorted(links[6122], reverse=rev).index(Z)]
                        )
                    step({0: [Y], 1: [X, X, B, B], 8: [6122] * extra}.get(j, []))
                    if j in (4, 6):
                        local[h, j, extra] = (list(a.journal(Y)), list(packets))
                if h != 5401:
                    paid[h, extra] = (
                        list(a.journal(Y))[: int(begin[Y]) + 12],
                        packets[:6],
                    )
                    zpaid[h, extra] = (list(a.journal(Z)), peer)
                    row = [
                        rev,
                        h,
                        extra,
                        [[u, a.words(u)[mark[u] :].tobytes().hex()] for u in marked],
                    ]
                    if back:
                        assert row in archive
                    else:
                        archive.append(row)
                advance_reserved(a, reverse=back)
                assert a.settled and not a.remaining
                if extra:
                    continue
                assert [
                    a.words(u)[begin[u] :].tobytes().hex() for u in (Y, B, X)
                ] == data[rev, h, 1, 2][2]
            assert all(v == zpaid[5403, 0] for v in zpaid.values())
            assert [q[0] for q in zpaid[5403, 0][1]] == [5636, Y, Y, 6122, 5636]
            if rev:
                assert all(v == paid[5403, 0] for v in paid.values())
                assert [q[0] for q in paid[5403, 0][1]] == [X, B, X, Z, B, Z]
            assert all(
                local[h, j, e] == local[5403, j, 0]
                for h, j, e in local
                if (h, j) != (5401, 6)
            )
        print(
            "Verified complete local inputs through the two launches. Reversed priority",
            rev,
        )

    file = HERE / "second_pilot.json"
    if record:
        with file.open("x") as f:
            f.write(dumps(archive, separators=(",", ":")) + "\n")
    assert archive == loads(file.read_text())


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--native"], ["--record"]):
        raise SystemExit("Enable assertions. Optionally pass --native.")
    C, links, starts, paths, data = read()
    if sys.argv[1:]:
        native(C, links, paths, data, sys.argv[1] == "--record")
    proof(links, starts, paths)
