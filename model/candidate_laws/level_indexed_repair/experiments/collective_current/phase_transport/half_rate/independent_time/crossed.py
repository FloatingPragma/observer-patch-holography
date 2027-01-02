"""Cross the launch timing with an independently priced change of funding."""

from gzip import decompress
from hashlib import sha256
from pathlib import Path
from runpy import run_path
import sys
import json

HERE = Path(__file__).resolve().parent
FILE = HERE / "crossed.json.gz"
M = run_path(str(HERE / "capture.py"))
PLANS = ("-", "3", "4", "34")


def acquire():
    from dataclasses import replace
    import numpy as np

    r = run_path(str(HERE / "passive_run.py"))
    from continuation import advance_reserved, reserve

    base, nodes, ring, shifts, _ = r["prepare"](202, False)
    amounts, doors = r["openings"]()[3]
    start = r["FULL"]["launch"](
        base,
        nodes,
        ring,
        amounts,
        [(d + j) % 3 for d, j in zip(doors, shifts, strict=True)],
    )
    u, c, x, h = ring[:4]
    index = nodes[x]
    rows = []
    for flip in (False, True):
        table = start.a.priority[:, ::-1].copy() if flip else start.a.priority
        init = type(start)(
            replace(start.a, sources=[], mask=start.a.mask * 0, priority=table)
        )
        _, roles = M["layout"](202, int(flip))
        for n in range(3):
            for plan in PLANS:
                b = reserve(init, {index: 3})
                if n:
                    advance_reserved(b, {index: n}, limit=0)
                marks = []
                for a in plan:
                    if a == "-":
                        continue
                    while b.credit[index] < 3 * int(a):
                        assert not b.settled
                        b.advance(limit=1)
                    assert b.credit[index] == 3 * int(a)
                    pair = []
                    for actor in (x, h):
                        t = r["LAB"]["PAY"](b, nodes[actor])
                        pair.append(None if t is None else list(map(int, t)))
                    marks.append(pair)
                b.advance()
                assert b.settled

                def record():
                    totals = [int(b.stock[-1]), int(b.sent[b.near == b.a.sink].sum())]
                    assert totals[0] == totals[1] + int(start.a.stock[-1])
                    return [[len(b.words(nodes[w])) for w in roles], totals]

                states = [record()]
                while b.remaining:
                    advance_reserved(b, {index: 1})
                    assert b.settled
                    states.append(record())
                if not rows:
                    ref = [
                        a.copy() for a in (b.stock, b.hand, b.sent, b.credit, b.debit)
                    ]
                assert all(
                    np.array_equal(a, w)
                    for a, w in zip(
                        (b.stock, b.hand, b.sent, b.credit, b.debit), ref, strict=True
                    )
                )
                assert all(i == index for i, k in b.funding_log)
                rows.append(
                    [
                        int(flip),
                        n,
                        plan,
                        marks,
                        sorted(
                            (int(k), list(v)) for (i, k), v in b.funding_log.items()
                        ),
                        states,
                        [b.words(nodes[w]).tobytes().hex() for w in roles],
                    ]
                )
            print(flip, n, len(rows), flush=True)
    return json.dumps(rows, separators=(",", ":")).encode()


DIGEST = "2c665b7991aba16632e8fc50fe17c1a2b1f5aec04da4f278fb5cdcf607bf0dc8"


def verify():
    from itertools import groupby

    raw = decompress(FILE.read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    if "--native" in sys.argv:
        assert acquire() == raw
    data = json.loads(raw)
    assert [line[:3] for line in data] == [
        [f, n, q] for f in (0, 1) for n in range(3) for q in PLANS
    ]
    tables = [M["layout"](202, f) for f in (0, 1)]
    old = M["T"]["archive"](2)
    all_counts = {}
    patterns = {}
    for flip, n, plan, marks, funding, stages, pages in data:
        chart, roles = tables[flip]
        u, c, x, h = roles[:4]
        p, s = roles[7:9]
        words = {w: bytes.fromhex(z) for w, z in zip(roles, pages, strict=True)}
        assert funding == ([[0, [n]]] if n else []) + [
            [pos[2], [1]] for pos, _ in stages[:-1]
        ]
        assert len(stages) == 4 - n
        for total, (ends, loss) in enumerate(stages, n):
            assert loss == [697 + total] * 2
            parts = {w: words[w][:i] for w, i in zip(roles, ends, strict=True)}
            count = tuple(
                tuple(page.count(j) for j in range(3)) for page in parts.values()
            )
            assert all_counts.setdefault(total, count) == count
            assert sum(count[0]) == (370, 370, 371, 375)[total]
            if total == 0:
                ref = old[202, False, bool(flip), plan][2]
                assert all(z.hex() == ref[str(w)] for w, z in parts.items())
        assert stages[-1][0] == list(map(len, words.values()))
        # Match the target job at both ends. Use its ordinal on this link.
        i = next(
            i
            for i, q in enumerate(words[u])
            if q < 3 and M["issues"](words[u][: i + 1]) == 372
        )
        door = words[u][i]
        recipient = chart[u][0][door]
        slot = 3 + chart[recipient][1].index(u)
        sent = words[u].count(door, 0, i + 1)
        assert (
            words[recipient].count(slot, 0, stages[-2][0][roles.index(recipient)])
            < sent
            <= words[recipient].count(slot)
        )
        for letter, pair in zip(plan.strip("-"), marks, strict=True):
            for a, ticket in zip((x, h), pair, strict=True):
                if not ticket:
                    assert a == h and n == 2 and letter == "3"
                    continue
                actor, b, out, inc, debit, credit = ticket
                assert (
                    actor == a
                    and chart[actor][0][out] == b
                    and chart[b][1][inc - 3] == a
                )
                j = [k for k, t in enumerate(words[a]) if t < 3][debit - 1]
                assert words[a][j] == out
                if actor == x:
                    assert j + 1 - debit == 3 * int(letter)
                if b in words:
                    z = [k for k, t in enumerate(words[b]) if t >= 3][credit - 1]
                    assert words[b][z] == inc and words[b].count(
                        inc, 0, z + 1
                    ) == words[a].count(out, 0, j + 1)
        seq = []
        for incoming, group in groupby(words[u][: stages[0][0][0]], lambda t: t >= 3):
            if incoming:
                names = [chart[u][1][j - 3] for j in group]
                seq.extend((w, str(int(c in names))) for w in names if w in (p, s))
        # Priority can exchange receipts within an intake. Use named ordinals.
        if not n:
            assert [w for w, _ in seq[:20]] == [p, s] * 10
        by_payer = {w: [bit for v, bit in seq if v == w] for w in (p, s)}
        word = "".join(by_payer[w][k] for k in range(4, 10) for w in (p, s))
        assert patterns.setdefault((n, plan), word) == word
    assert [patterns[0, q] for q in PLANS] == [
        w * 3 for w in ("1010", "0011", "1100", "0101")
    ]
    assert patterns[1, "-"][:8] == patterns[0, "34"][:8] == "01010101"
    assert patterns[1, "-"][8:] == "1010"
    assert {patterns[2, q] for q in PLANS} == {"010101101010"}
    print("24 purchases. Costs 3, 2, 1. Same U job", recipient, sent)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    verify()
