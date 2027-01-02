"""Compare two fixed six-unit operations and read the response to one later unit."""

from gzip import decompress
from hashlib import sha256
from itertools import product
from pathlib import Path
from runpy import run_path
import json
import sys

HERE = Path(__file__).resolve().parent
P = run_path(str(HERE / "selector.py"))
Q, S, U = P["Q"], P["S"], P["U"]
OUT = HERE / "six.json.gz"
DIGEST = "ae5a8a6415125494bc3eb8a6398e6c4caba7eaf8ef46e61899bb1b4673a7b0f1"


def cases():
    return product((False, True), P["SHIFTS"], (0, 1), (0, 1), (0, 114, 115))


def orders(s, c, probe):
    # Neither the route nor the measured phase is available here.
    m = 30 + 3 * s
    charges = (0, 3, 1, 0, 0, 2) if c else (1,) * 6
    plan = {
        u: [(m * (2 if u in (8, 23) else 1), g)]
        for u, g in zip(U[1:-1], charges, strict=True)
        if g
    }
    if probe:
        plan.setdefault(8, []).append((probe + 6 * s, 1))
    return plan


def acquire(jobs=None):
    tools = run_path(str(HERE / "acquire.py"))
    A, meter = tools["A"], tools["S"]["M"]
    fund = A["FUND"]
    menu, _ = S["F"]["read"]("fresh")
    opts = menu[Q["CASE"]][-1]
    _, _, ways = S["setting"](opts)
    settings = {
        (pr, h): A["R"]["SWAP"](A["R"]["A"]["apparatus"](pr), h, 19)
        for pr in (False, True)
        for h in (40, 8)
    }

    def one(key, h, reverse):
        pr, s, a, c, probe = key
        app, idx = settings[pr, h]
        assert idx[h] == 0 and idx[19] == app.bea
        x, y = int(idx[19]), int(idx[40])
        bank = S["prepare"](
            A, app, idx, opts, ways.index(3 if a else 10), True, reverse
        )
        todo = orders(s, c, probe)
        extras = {int(idx[u]): sum(g for _, g in seq) for u, seq in todo.items()}
        r = A["N"]["reserve"](bank, {x: 600, y: 600, **extras})
        offset = (19 - int(r.progress[0])) % 2
        fund(r, {x: 600}, limit=1 + offset, reverse=reverse)
        assert r.debit[x] == 3 and r.debit[y] == 0
        pay, log, bills = {y: 600}, [], []
        ref = None
        for step in range(2, 400):
            fund(r, pay, limit=1, reverse=reverse)
            pay = {}
            for u in list(todo):
                i = int(idx[u])
                n, cost = todo[u][0]
                if r.credit[i] >= n:
                    pay[i] = cost
                    log.append([u, len(r.words(i)), cost])
                    todo[u].pop(0)
                    if not todo[u]:
                        del todo[u]
            if ref is None:
                first = Q["short"](S["turns"](r.words(x).tobytes()))
                if first is None:
                    continue
                ref = first + 1
            if h == 40 and len(bills) < 2 and r.credit[x] == ref + 20 + len(bills):
                bills.append(Q["stop"](meter, r, idx, 19))
            if not todo and (h == 8 or len(bills) == 2):
                break
        else:
            raise AssertionError("Missing reading")
        fund(r, pay, limit=400 - step, reverse=reverse)
        assert not r.remaining and r.debit[x] == r.debit[y] == 600
        return (*P["journal"](r, idx, log), bills)

    for key in cases() if jobs is None else jobs:
        data = one(key, 40, False)
        assert data == one(key, 40, True)
        log, raw, marks, bills = data
        other = []
        if not key[-1]:
            peer = one(key, 8, False)
            assert peer == one(key, 8, True) and peer[:2] == data[:2]
            other = peer[2]
        yield [*key, log, raw, marks, bills, other]


def records():
    data = decompress(OUT.read_bytes())
    assert sha256(data).hexdigest() == DIGEST
    rows = json.loads(data)
    assert [tuple(row[:5]) for row in rows] == list(cases())
    if "--native" in sys.argv:
        assert list(acquire()) == rows
    return rows


def check(rows):
    first = run_path(str(HERE / "phase_clock.py"))["first_influence"]
    journals, before, capacities = {}, {}, {}
    for pr, s, a, c, n, log, raw, (marks, digest), bills, other in rows:
        b = tuple(map(bytes.fromhex, raw))
        # Check the actual funding positions on each worker's own book.
        plan = orders(s, c, n)
        for u, pos, g in log:
            threshold, cost = plan[u].pop(0)
            w = b[U.index(u)]
            end = S["receipt"](w, threshold)
            assert g == cost and end <= pos < len(w)
            assert all(code >= 3 for code in w[end:pos]) and w[pos] < 3
        assert not any(plan.values())
        peers = [40] if n else [40, 8]
        assert P["reports"](pr, b, peers) == ([marks] if n else [marks, other[0]])
        t = S["turns"](b[0])
        j = Q["short"](t) + 1
        assert j == 21 + 2 * s
        m = 54 + 3 * s
        initial = S["sample"](b[5], 10, 18, check_rates=True)
        gap = S["sample"](b[5], 10, m, check_rates=True)
        assert initial == 1 + 2 * a and gap == 1 + 2 * (a ^ c)
        v = S["receipt"](b[5], m)
        prefix = b[5][:v]
        assert before.setdefault((pr, s, a, c), prefix) == prefix
        links = P["G"]["ROUTES"](pr, b)
        downstream = first(b, links, v - 1, 5)
        assert downstream[0] == j + 16
        assert downstream[1] < 114 + 6 * s
        if n:
            end = S["receipt"](b[0], j + 19)
            common = b[0][:end], marks[: j + 19]
            assert before.setdefault((s, n), common) == common
            # The phase reading is made at 10 before 8's test. Predict
            # the difference of two carried reports without using the route.
            rise = marks[j + 20] - marks[j + 19]
            expected = (3 - gap) // 2
            assert (rise != expected) == (n == 115 and not a and not c)
            assert (t[j + 19], t[j + 20]) == (80 + 4 * s + (1 - a) * c, 82 + 4 * s)
            assert marks[j + 19 : j + 21] == [
                j + 19 - a * c,
                j + 19 + (n == 114 and not a and not c),
            ]
        else:
            assert t[j + 19 : j + 21] == (81 + 4 * s, 83 + 4 * s)
            assert marks[j + 19 : j + 21] == [j + 19] * 2
            assert other[0][j - 2] == 61 + 6 * s + c
            assert other[0][j + 1] == 68 + 6 * s + c * (a + 1)
            alt = journals.setdefault((s, 8), {})
            assert alt.setdefault((c, a * c), other) == other
        key = (a, c) if n else None
        table = journals.setdefault((s, n), {})
        data = b[0], marks, digest
        assert table.setdefault(key, data) == data
        assert len(bills) == 2
        for k, (at, word, rc) in enumerate(bills, j + 20):
            assert at == S["receipt"](b[0], k) and rc == 8
            limit = 600 + k - 3 * t[k - 1]
            assert bytes.fromhex(word) == bytes(i % 3 for i in range(limit))
            capacities[s, a, c, n, k - j] = limit
    for s in P["SHIFTS"]:
        for n, size in ((0, 1), (8, 3), (114, 4)):
            assert len({v[-1] for v in journals[s, n].values()}) == size
        for a, c in product((0, 1), repeat=2):
            for k in (20, 21):
                assert capacities[s, a, c, 114, k] == capacities[s, a, c, 115, k]
            assert capacities[s, a, c, 114, 21] == 396 - 10 * s
    print(
        len(rows),
        "settings, 40 predictions with the probe, 10 misses at the later threshold.",
    )
    print("240 refusal readings verified.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check(records())
