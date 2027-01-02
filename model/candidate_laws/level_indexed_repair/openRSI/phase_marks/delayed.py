"""At 23, delay one grant across a full burst. Compare passive and mounted copies."""

from gzip import decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
EX = (
    HERE.parents[1]
    / "experiments/tidal_shape/reply_area/three/echo/ring/pitch"
    / "transfer/list/click/arms/twins/exchange"
)
TWO = run_path(str(EX / "two_readings.py"))
T, S = TWO["T"], TWO["T"]["S"]
ARCHIVE = HERE / "delayed.json.gz"
DIGEST = "826831b5f8f8bd7679b39de27bad07aad614a97def8c9fe8fbb5a3b97069a541"
JOBS = [(p, 0, 0, c, 114, y) for p, c, y in product((False, True), (0, 1), (118, 121))]


def acquire():
    import ctypes
    import numpy as np

    source = run_path(str(EX / "acquire.py"))
    A, meter = source["A"], source["S"]["M"]
    fund, Q = A["FUND"], T["Q"]
    opts = S["F"]["read"]("fresh")[0][Q["CASE"]][-1]
    _, _, ways = S["setting"](opts)
    settings = {
        p: A["R"]["SWAP"](A["R"]["A"]["apparatus"](p), 40, 19) for p in (False, True)
    }
    starts = {}

    def trial(key, reverse, request):
        p, s, a, c, x, y = key
        app, idx = settings[p]
        if (p, reverse) not in starts:
            starts[p, reverse] = S["prepare"](
                A, app, idx, opts, ways.index(10), True, reverse
            )
        ids = {u: int(idx[u]) for u in T["U"]}
        left, right, h = map(ids.get, (19, 40, 23))
        todo = TWO["orders"](s, a, c, x, y)
        extras = {ids[u]: sum(g for _, g in seq) for u, seq in todo.items()}
        bank = A["N"]["reserve"](starts[p, reverse], {left: 600, right: 600, **extras})
        fund(
            bank,
            {left: 600},
            limit=1 + (19 - int(bank.progress[0])) % 2,
            reverse=reverse,
        )
        assert bank.debit[left] == 3 and bank.debit[right] == 0
        pay, log, bills = {right: 600}, [], []
        donor = 3 if p else 5
        for step in range(2, 400):
            before = int(bank.debit[h])
            fund(bank, pay, limit=1, reverse=reverse)
            pay = {}
            if request and bank.debit[h] > before:
                word = bank.words(h).tobytes()
                if word.count(donor) == 78:
                    assert word[-1] < 3
                    recorded = [bank.words(ids[u]).tobytes() for u in T["U"]]
                    lab = meter["Lab"](bank, ids)
                    req = np.array([h], dtype=np.int32)
                    rc = lab.engine.mounted(
                        ctypes.byref(lab.view),
                        bank.a.sink,
                        bank.a.bea,
                        bank.front.shape[1],
                        req.ctypes.data,
                        1,
                    )
                    assert rc in (0, 8)
                    ticket = lab.ticket(23) if rc == 0 else None
                    after = [bank.words(ids[u]).tobytes() for u in T["U"]]
                    assert all(
                        end.startswith(old)
                        for old, end in zip(recorded, after, strict=True)
                    )
                    return [
                        log,
                        [w.hex() for w in recorded],
                        rc,
                        ticket,
                        [
                            end[len(old) :].hex()
                            for old, end in zip(recorded, after, strict=True)
                        ],
                    ]
            for u in list(todo):
                j = ids[u]
                k, cost = todo[u][0]
                if bank.credit[j] >= k:
                    pay[j] = cost
                    log.append([u, len(bank.words(j)), cost])
                    todo[u].pop(0)
                    if not todo[u]:
                        del todo[u]
            if len(bills) < 3 and bank.credit[left] == 41 + len(bills):
                bills.append(Q["stop"](meter, bank, idx, 19))
            if not todo and len(bills) == 3:
                break
        assert not request
        fund(bank, pay, limit=400 - step, reverse=reverse)
        assert bank.debit[left] == bank.debit[right] == 600 and not bank.remaining
        assert all(bank.funding_log[ids[u], pos] == (v,) for u, pos, v in log)
        raw = [bank.words(ids[u]).tobytes().hex() for u in T["U"]]
        stamps = [T["D"]["stamp"](bank, j, None) for j in (left, right)]
        pages = [list(bank.journal(ids[u])) for u in T["U"]]
        return [*key, log, raw, *stamps, bills], pages

    output = []
    origins = {}
    for key in JOBS:
        row, pages = trial(key, False, False)
        assert (row, pages) == trial(key, True, False)
        p, _, _, c, _, y = key
        if not c:
            if y == 118:
                origins[p] = pages
            else:
                for u, early, late in zip(T["U"], origins[p], pages, strict=True):
                    if u != 23:
                        assert early == late
                    else:
                        diffs = [
                            (a.copy(), b.copy())
                            for a, b in zip(early, late, strict=True)
                            if a != b
                        ]
                        assert [
                            (
                                a["version"],
                                a.pop("grantsSincePrevious", []),
                                b.pop("grantsSincePrevious", []),
                            )
                            for a, b in diffs
                        ] == [(239, [1], []), (243, [], [1])]
                        assert all(a == b for a, b in diffs)
        action = trial(key, False, True)
        assert action == trial(key, True, True)
        output.append([row, action])
    return output


def check(rows):
    early = {}
    assert [tuple(row[:6]) for row, _ in rows] == JOBS
    for row, action in rows:
        p, s, a, c, x, y, log, raw, r19, r40, bills = row
        words = tuple(map(bytes.fromhex, raw))
        T["D"]["verify_log"](log, words, TWO["orders"](s, a, c, x, y))
        assert T["D"]["P"]["G"]["REPORTS"](p, words) == [r40[0], r19[0]]
        assert S["sample"](words[5], 10, 54, check_rates=True) == 1 + 2 * c
        assert r40[0][40:42] == [38, 38] and r19[0][41] == 41 - c
        prediction, reports, grants, prices, *_ = TWO["FIT"]["forecast"](
            *row[:6], TWO["orders"](s, a, c, x, y)
        )
        assert prediction == raw and sorted(grants) == sorted(log)
        assert (reports[0], reports[7]) == (r19[0], r40[0])
        assert len(bills) == 3
        for i, (pos, string, code) in enumerate(bills):
            assert pos == S["receipt"](words[0], 41 + i) and code == 8
            assert prices[pos] == 401 - 5 * i
            assert bytes.fromhex(string) == bytes(j % 3 for j in range(prices[pos]))
        paid, recorded, rc, ticket, changes = action
        before = list(map(bytes.fromhex, recorded))
        assert all(w.startswith(v) for w, v in zip(words, before, strict=True))
        assert sorted(paid) == sorted(
            [g for g in log if g[1] < len(before[T["U"].index(g[0])])]
        )
        donor = 3 if p else 5
        h = words[4]
        i = 238 - c
        j = i + 3 - int(c and y == 121)
        assert len(before[4]) == j
        assert h[:i].count(donor) == 78 and h[i - 1] >= 3 and h[j] >= 3
        assert h[i:j] == bytes((1, 2, 0))[: j - i]
        assert sum(v >= 3 for v in h[:i]) == 120 - c
        assert [at for u, at, g in log if u == 23] == [120 - c, i + 4 * int(y == 121)]
        spare = (
            2 * sum(v >= 3 for v in h[:j]) - j + sum(g for u, at, g in paid if u == 23)
        )
        assert spare == int(y == 118 and c == 0)
        want = [""] * 8
        if spare:
            assert rc == 0 and ticket[:4] == [23, 10, 1, 3 if p else 4]
            assert ticket[4] == 1 + sum(v < 3 for v in before[4])
            assert ticket[5] == 1 + sum(v >= 3 for v in before[5])
            want[4] = "01"
            want[5] = "03" if p else "04"
        else:
            assert rc == 8 and ticket is None
        assert changes == want
        if y == 118:
            early[p, c] = row, action
        else:
            other, first = early[p, c]
            assert log[:-1] == other[6][:-1] and bills == other[10]
            changed = [
                u for u, v, w in zip(T["U"], raw, other[7], strict=True) if v != w
            ]
            assert changed == ([23, 40] if c else [])
            if not c:
                assert h[j] == donor and h[j + 1] == 1
                assert first[1] == recorded and other[8:10] == row[8:10]
    print("Two priorities. Two identical gap-one contact histories per priority.")
    print(
        "Mounted copies: two payments to 10, six refusals. Gap-three control differs."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    data = decompress(ARCHIVE.read_bytes())
    assert sha256(data).hexdigest() == DIGEST
    rows = json.loads(data)
    check(rows)
    if "--reacquire" in sys.argv:
        assert rows == acquire()
        print(
            "Both service traversals agree, expanded passive journals compared by value."
        )
