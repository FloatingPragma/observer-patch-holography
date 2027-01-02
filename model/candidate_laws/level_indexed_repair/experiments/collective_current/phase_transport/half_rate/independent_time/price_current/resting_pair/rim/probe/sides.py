"""Run isolated and joint requests at the same U appointment on matched copies."""

from collections import Counter
from dataclasses import replace
from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
Q = run_path(str(HERE / "read.py"))
A, F, R, J = (Q[name] for name in ("A", "F", "R", "J"))
U, C, X, H, V, Y, D = J["RING"]
P, S = F["P"], F["S"]
SETS = ((62094, 1, 9), (64844, 1, 8), (64844, 1, 9), (64844, 0, 8))
PLANS = ("XXC", "DD", "DDCXDCD", "DDCXCDD")
FILE = HERE / "sides.json.gz"


def acquire():
    src = run_path(str(R["LAB"] / "passive_run.py"))
    base, nodes, ring, shifts, _ = src["prepare"](202, False)
    keys = sorted(nodes)
    slot = 3 + F["layout"]()[0][U][1].index(P)
    rows = []
    for case in (54, 71, 84):
        amounts, doors = src["openings"]()[case]
        hot = src["FULL"]["launch"](
            base,
            nodes,
            ring,
            amounts,
            [(j + k) % 3 for j, k in zip(doors, shifts, strict=True)],
        )
        start = [(int(hot.a.stock[nodes[w]]), int(hot.a.hand[nodes[w]])) for w in keys]
        for site, i, k in SETS:
            stock = hot.a.stock.copy()
            stock[nodes[A["A"]]] += i - 1
            stock[nodes[site]] += 9
            bank = type(hot)(
                replace(hot.a, sources=[], mask=hot.a.mask * 0, stock=stock)
            )
            while bank.words(nodes[U]).tobytes().count(slot) < k:
                assert not bank.settled
                bank.advance(limit=1)
            cut = {w: len(bank.words(nodes[w])) for w in keys}
            tests = [
                A["appendix"](bank, nodes, plan, src["LAB"]["PAY"], cut)
                for plan in PLANS
            ]
            bank.advance()
            assert bank.settled
            pages = [bank.words(nodes[w]).tobytes().hex() for w in keys]
            rows.append((case, site, i, k, start, list(cut.values()), pages, tests))
    raw = json.dumps((keys, rows), separators=(",", ":")).encode()
    if "--record" in sys.argv:
        with FILE.open("xb") as stream:
            stream.write(compress(raw, mtime=0))
    assert decompress(FILE.read_bytes()) == raw
    print(sha256(raw).hexdigest())


def check():
    chart, _, _ = F["layout"]()
    book = J["B"]
    openings = book["load"](R["LAB"] / "aliases.json.gz", book["OPENINGS"])
    raw = decompress(FILE.read_bytes())
    assert (
        sha256(raw).hexdigest()
        == "7d2e9ffb00532bf97879f72a5e6687390a7d80fb5d006fdc411db48aa365c26b"
    )
    keys, rows = json.loads(raw)
    assert keys == sorted(chart)
    assert [r[:4] for r in rows] == [
        [case, *key] for case in (54, 71, 84) for key in SETS
    ]
    members = sorted(
        set(R["WHO"].values()) | {v for w in R["WHO"].values() for v in chart[w][0]}
    )
    initial = {}
    prefixes = {}
    panel = Counter()
    for case in (54, 71, 84):
        conditions = []
        for j, (opening, site, i, k, start, lengths, pages, samples) in enumerate(
            row for row in rows if row[0] == case
        ):
            amounts = openings[case][0]
            books = F["decode"](keys, pages)
            pre, status = Q["recover"](chart, keys, start, site, 9, i, books, lengths)
            past = list(Q["intakes"](chart, pre[U]))
            assert sum(P in g for g in past) == k and P in past[-1]
            later = books[U][len(pre[U]) :]
            assert later[0] < 3
            side = tuple(
                tuple(status[w] for w in ws) for ws in ((U, X, C, H), (V, Y, D))
            )
            conditions.append(side)
            assert all(
                status[w][0] == len(pre[w]) - len(pre[w].rstrip(bytes((3, 4, 5))))
                for w in J["RING"]
            )
            assert J["release"](J["RING"], amounts, pre) == tuple(
                status[w] for w in J["RING"]
            )
            prefixes[case, j] = pre
            panel[j] += 1
            assert initial.setdefault(j, side) == side
            controls = []
            for plan, (jobs, edits) in zip(PLANS, samples, strict=True):
                assert set(edits) <= set(map(str, members))
                controls.append(
                    J["check_probe"](
                        chart,
                        members,
                        pre,
                        amounts,
                        plan,
                        (jobs, [edits.get(str(w), "") for w in members]),
                    )
                )
            a, b, e, swap = (r[-1] for r in controls)
            bits = (a == D, b == C)
            free = (
                C in past[-1],
                C in next(g for g in Q["intakes"](chart, later) if S in g),
            )
            assert bits == ((1, 0), (0, 1), (1, 1), (0, 0))[j]
            assert e == (C, Y, None, None)[j] and swap is None
            assert (e is not None) == (bits[0] != bits[1])
            assert free == (not bits[0], bits[1])
            print(case, j, side, bits, e, swap, free)
        for col in range(2):
            assert Counter(r[col] for r in conditions[:2]) == Counter(
                r[col] for r in conditions[2:]
            )
        assert all(prefixes[case, 0][w] == prefixes[case, 2][w] for w in (U, C))
        assert prefixes[case, 1][U] != prefixes[case, 3][U]
    assert panel == {i: 3 for i in range(4)}
    assert all(
        len({prefixes[case, j][V] for case in (54, 71, 84)}) == 3 for j in range(4)
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    if sys.argv[1:] in (["--renew"], ["--record"]):
        acquire()
    elif sys.argv[1:]:
        raise SystemExit(
            "Use --renew to repeat or --record to create an absent archive"
        )
    check()
