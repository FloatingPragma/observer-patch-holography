"""Can T predict the early probability from a pair of later appointments?"""

from collections import defaultdict
from gzip import decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
C = run_path(str(HERE / "clear.py"))
L = C["L"]
EXPECTED = "c3e69be534433b8a979995ee87d45e05273ec153ffe74352b475e5c9df7a65b0"


def mark(z, reader, chart, k):
    from itertools import groupby

    u, companion, p, _ = reader
    pay = [
        [chart[u][1][o - 3] for o in block]
        for inc, block in groupby(z[u], lambda o: o >= 3)
        if inc
    ]
    return int(companion in [g for g in pay if p in g][k - 1])


def check():
    _, readers, rings, chart, _ = L["Q"]["LAB"]["layout"](202)
    roles = L["A"]["sites"](rings, chart)
    x, b, c, t, _, _, payer = roles
    slot = chart[b][1].index(payer) + 3
    assert chart[t][0][1] == 65165 and chart[t][1][2] == 65161
    answers = defaultdict(dict)
    selected = defaultdict(dict)
    arms = defaultdict(dict)
    counts = set()
    panel = {}
    joined = []
    launch = {
        key: state
        for n, s, key, state, _ in L["A"]["M"]["openings"]()
        if n == 202 and not s
    }
    assert chart[x][1][:2] == (65273, 65263)
    assert L["SIGNS"] == ("fbf", "fbo", "obf", "obo")
    guards = set()
    early = {
        key: before
        for n, s, key, before, _ in json.loads(
            decompress((HERE / "full.json.gz").read_bytes())
        )
    }
    for got, stop, filename, stamp in (
        (1, 7, "full", C["DIGEST"][1]),
        (7, 19, "late", EXPECTED),
    ):
        raw = decompress((HERE / (filename + ".json.gz")).read_bytes())
        assert sha256(raw).hexdigest() == stamp
        for n, s, key, tickets, studies in json.loads(raw):
            if s:
                assert got == 1
                continue
            assert n == 202 and tickets == early[key]
            for (k, late, funding, hexes, shell), ids in zip(
                studies, product(range(got, stop), range(2)), strict=True
            ):
                assert (k, late) == ids
                z = {int(v): bytes.fromhex(h) for v, h in hexes.items()}
                assert z.keys() == chart.keys()
                expect = {
                    str(x): C["when"](z[x], 2 * k - 1 + late),
                    str(b): C["when"](z[b], k, slot),
                    str(c): C["when"](z[c], 2 * k + 3, following=True),
                }
                # A credit to C can itself cause a new issue with no
                # intervening receipt. Check pre-credit balance at that cut.
                if funding != expect:
                    at = funding[str(c)]
                    assert funding == {**expect, str(c): expect[str(c)] - 1}
                    assert not any(c in ticket[:2] for ticket in tickets)
                    assert launch[key][sorted(chart).index(c)][0] == 1
                    assert sum(1 if op >= 3 else -1 for op in z[c][:at]) == 0
                    assert z[c][at - 1] < 3 and z[c][at] < 3
                    joined.append((k, late, key, at))
                guards.add(shell)
                counts.add(C["counts"](chart, tickets, z))
                a, close = L["answer"](chart, roles, k, z[t])
                assert key not in answers[k, late]
                answers[k, late][key] = a
                panel[k, late, key] = z
                live = z[x][6 * k + 8]
                assert live == (4 if k <= 8 and not late else 3)
                left, right = [mark(z, r, chart, k) for r in readers[::2]]
                assert right == int((key[-1] == "o") == bool(k % 2))
                assert left == (
                    int((key[0] == "o") == bool(k % 2)) if k <= 13 else int(k <= 15)
                )
                assert a == int(live == 3 or left != right)
                if k <= 8:
                    C["follows"](chart, z, t, close, readers, k)
                if late:
                    selected[k][key] = int(z[t][6 * k + 28] == 1)
                arms[k, key][late] = tuple(z[u][: 6 * k + 30] for u, *_ in readers)

    def bits(d):
        return "".join(str(d[a]) for a in L["SIGNS"])

    assert guards == {97} and len(counts) == 1
    assert joined == [(12, 0, "obf", 84)]
    assert len(panel) == 144
    for k in range(1, 19):
        assert bits(answers[k, 0]) == ("0110" if k <= 8 else "1111")
        assert bits(answers[k, 1]) == "1111"
        assert bits(selected[k]) == (
            ("0010" if k % 2 else "0100") if k <= 8 else ("1111" if k <= 14 else "0000")
        )
        same = bits({a: int(arms[k, a][0] == arms[k, a][1]) for a in L["SIGNS"]})
        assert same == {12: "1100", 13: "0011", 15: "0000", 18: "1010"}.get(k, "1111")
        if k in (9, 10):
            for key in L["SIGNS"]:
                p, q = panel[k, 0, key], panel[k, 1, key]
                changed = {v for v in chart if p[v] != q[v]}
                assert t not in changed and x in changed
                if k == 9 and key == "obf":
                    assert changed == {x}
        if k == 14:
            assert all(
                len({panel[k, h, key][t] for key in L["SIGNS"]}) == 1 for h in (0, 1)
            )
    for start in (7, 13):
        scores = [0] * 5
        for k in range(start, start + 6):
            i = k - int(k % 2 == 0)
            for a in L["SIGNS"]:
                pred = selected[i][a] + selected[i + 1][a]
                for col, ok in enumerate(
                    (
                        answers[k, 0][a] == (a[0] != a[-1]),
                        answers[k, 1][a] == 1,
                        selected[k][a] == (a == ("obf" if k % 2 else "fbo")),
                        answers[k, 0][a] == pred,
                        arms[k, a][0] == arms[k, a][1],
                    )
                ):
                    scores[col] += ok
        assert scores == ([16, 24, 12, 8, 22] if start == 7 else [12, 24, 14, 0, 16])
        print(
            start,
            "through",
            start + 5,
            "out of 24: early, later, issue, sum, three prefixes",
            scores,
        )

    for n, s, k, key, mode, _, answer, _, z, layout, roles, *_ in L["samples"]():
        if n == 5 and mode == "XBC":
            v = roles[0]
            assert z[v][6 * k + 8] % 8 == 3 and layout[v][1][0] == 1663
            assert answer == int(k > 1 or key[0] != key[-1])
    print(
        "Both primary signs still readable through start 13. Only the first eight starts give the relation. The payer warning fails on Level 5."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
