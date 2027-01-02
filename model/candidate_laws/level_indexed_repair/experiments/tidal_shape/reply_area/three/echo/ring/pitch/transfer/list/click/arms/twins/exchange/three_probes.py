"""Read the same phase on three successive pairs of purchases."""

from gzip import decompress
from hashlib import sha256
from itertools import product
from pathlib import Path
from runpy import run_path
import json
import sys

HERE = Path(__file__).resolve().parent
D = run_path(str(HERE / "paired_probe.py"))
U, S, Q = D["U"], D["S"], D["Q"]
OUT = HERE / "three_probes.json.gz"
DIGEST = "ec793243d16c64834f19534a16434c611ad754874425d0d611317b6e80b870a0"


def cases():
    return product(
        (False, True),
        (0, 7),
        (0, 1),
        (0, 1),
        (2, 3, 4),
        ("000", "001", "010", "011", "100", "101", "110", "111"),
    )


def plan(s, a, c, n, bits):
    data = D["plan"](s, a, c, 117 + int(bits[0] if bits else "0"))
    if not bits:
        for u in (8, 23):
            data[u].pop()
        return data
    for i in (1, 2):
        step = 6 * s + (6 * n - 1) * i
        data[8].append((114 + step, 1))
        data[23].append((117 + int(bits[i]) + step, 1))
    return data


QUIET = HERE / "quiet_work.json.gz"
CONTROL = "c85c564a52e20699f4186de856513107508d0ce0f332f2fab4ac47e0c780357e"


def work_cases():
    return product(
        (False, True), (0, 7), (0, 1), (0, 1), (2, 3, 4, 5), ("", "000", "111")
    )


def target(s, n, i):
    return 42 + 2 * s + 2 * n * i


def acquire(work=False, jobs=None, orders=plan, stop_at=target, after=None):
    tools = run_path(str(HERE / "acquire.py"))
    A, meter = tools["A"], tools["S"]["M"]
    fund = A["FUND"]
    opts = S["F"]["read"]("fresh")[0][Q["CASE"]][-1]
    _, _, ways = S["setting"](opts)
    settings = {
        p: A["R"]["SWAP"](A["R"]["A"]["apparatus"](p), 40, 19) for p in (False, True)
    }
    starts = {}

    def run(key, reverse):
        pr, s, a, c, n, bits = key
        app, idx = settings[pr]
        if (pr, a, reverse) not in starts:
            starts[pr, a, reverse] = S["prepare"](
                A, app, idx, opts, ways.index(3 if a else 10), True, reverse
            )
        bank = starts[pr, a, reverse]
        x, y = int(idx[19]), int(idx[40])
        todo = orders(s, a, c, n, bits)
        extras = {int(idx[u]): sum(cost for _, cost in seq) for u, seq in todo.items()}
        r = A["N"]["reserve"](bank, {x: 600, y: 600, **extras})
        fund(r, {x: 600}, limit=1 + (19 - int(r.progress[0])) % 2, reverse=reverse)
        assert r.debit[x] == 3 and r.debit[y] == 0
        pay, log, bills = {y: 600}, [], []
        for step in range(2, 400):
            fund(r, pay, limit=1, reverse=reverse)
            pay = {}
            for u in list(todo):
                i = int(idx[u])
                t, g = todo[u][0]
                if r.credit[i] >= t:
                    pay[i] = g
                    log.append([u, len(r.words(i)), g])
                    todo[u].pop(0)
                    if not todo[u]:
                        del todo[u]
            if work:
                # Measure just after the working issue, before the next receipt.
                next_turn = 83 + 4 * s + len(bills) * 2 * (4 * n - 1)
                if len(bills) < 2 and r.debit[x] == 3 * next_turn:
                    bills.append(Q["stop"](meter, r, idx, 19))
            elif len(bills) < 3 and r.credit[x] == stop_at(s, n, len(bills)):
                bills.append(Q["stop"](meter, r, idx, 19))
            if not todo and len(bills) == (2 if work else 3):
                break
        else:
            raise AssertionError("Missing stop")
        fund(r, pay, limit=400 - step, reverse=reverse)
        assert r.debit[x] == r.debit[y] == 600 and not r.remaining
        assert all(r.funding_log[int(idx[u]), j] == (g,) for u, j, g in log)
        raw = [r.words(int(idx[u])).tobytes().hex() for u in U]
        reading = [log, raw, D["stamp"](r, x, None), D["stamp"](r, y, None), bills]
        if after is not None:
            after(key, r, idx, reverse)
        return reading

    if jobs is None:
        jobs = work_cases() if work else cases()
    for key in jobs:
        data = run(key, False)
        assert data == run(key, True)
        yield [*key, *data]


def records(work=False):
    data = decompress((QUIET if work else OUT).read_bytes())
    assert sha256(data).hexdigest() == (CONTROL if work else DIGEST)
    rows = json.loads(data)
    assert [tuple(r[:6]) for r in rows] == list(work_cases() if work else cases())
    if "--native" in sys.argv:
        assert list(acquire(work)) == rows
    return rows


def read(row, work):
    pr, s, a, c, n, bits, log, raw, u, v, bills = row
    b = tuple(map(bytes.fromhex, raw))
    D["verify_log"](log, b, plan(s, a, c, n, bits))
    assert D["P"]["G"]["REPORTS"](pr, b) == [v[0], u[0]]
    t = S["turns"](b[0])
    g = S["sample"](b[5], 10, 54 + 3 * s, check_rates=True)
    assert g == 1 + 2 * (a ^ c)
    period = 4 * n - 1
    visible = ""
    if bits:
        links = D["P"]["G"]["ROUTES"](pr, b)
        for i, bit in enumerate(bits):
            k = 42 + 2 * s + 2 * n * i
            turn = 82 + 4 * s + period * i
            signal = int(bit) * (3 - g) // 2
            assert t[k - 1] == turn and u[0][k - 1] == k - 2 + signal
            assert D["L"]["last"](b, links, k) == (turn - 4 + signal, k - 2 + signal)
            visible += str(signal)
    assert len(bills) == (2 if work else 3)
    capacities = []
    for i, (where, word, refusal) in enumerate(bills):
        if work:
            target = 83 + 4 * s + 2 * period * i
            assert where == D["P"]["G"]["positions"](b[0], 2)[target - 1] + 1
        else:
            assert where == S["receipt"](b[0], 42 + 2 * s + 2 * n * i)
        sent = bytes.fromhex(word)
        assert refusal == 8 and sent == bytes(i % 3 for i in range(len(sent)))
        credit = sum(op >= 3 for op in b[0][:where])
        assert len(sent) == 600 + 2 * credit - where
        capacities.append(len(sent))
    if work:
        # Ledger only. Move both endpoints one period later.
        pos = D["P"]["G"]["positions"](b[0], 2)
        start = 83 + 4 * s + period
        assert pos[start + 2 * period - 1] - pos[start - 1] == 7 * period
    if not work:
        assert capacities == [396 - 10 * s - (10 * n - 3) * i for i in range(3)]
    return visible, capacities


def check(rows, control):
    full, words, totals = {}, {}, {}
    for work, group in ((False, rows), (True, control)):
        for row in group:
            p, s, a, c, n, bits, log, raw, u, v, bills = row
            visible, caps = read(row, work)
            if bits:
                # Same signed words for both sponsors. The other party never
                # sees even the selected answers in its own complete journal.
                base = raw[0], raw[7], v
                assert words.setdefault((p, s, n), base) == base
                key = p, s, n, visible
                assert full.setdefault(key, u) == u
            if work:
                paid = bool(bits)
                delta = caps[0] - caps[1]
                assert totals.setdefault((n, paid), delta) == delta
    for p, s, n in product((False, True), (0, 7), (2, 3, 4)):
        options = [u for (pr, m, k, _), u in full.items() if (pr, m, k) == (p, s, n)]
        assert len(set(u[1] for u in options)) == len(options) == 8
        for j, col in enumerate(zip(*(u[0] for u in options), strict=True), 1):
            assert len(set(col)) == 1 + int(
                j in [42 + 2 * s + 2 * n * i for i in range(3)]
            )
    for n in (2, 3, 4, 5):
        assert totals[n, False] == 5 * (4 * n - 1)
        assert totals[n, False] - totals[n, True] == 1
    print(
        "Three purchases per relay:",
        len(rows),
        "settings.",
        len(control),
        "work controls.",
    )
    print("Two-period costs", totals)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check(records(), records(True))
