"""A delayed choice at relay 23 with one changed entry across two journals."""

from gzip import decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
L = run_path(str(HERE / "last_issue.py"))
P, Q, S, U = L["P"], L["Q"], L["S"], L["P"]["U"]
OUT = HERE / "paired_probe.json.gz"
DIGEST = "4f4e5115569049049fc9128756eea002ad171873b8ef19b15d60faeefe3c5d68"
SHIFTS = (0, 1, 5, 12, 18)
MENU = (117, 118, 119, 120)


def cases():
    return product((False, True), SHIFTS, (0, 1), (0, 1), MENU)


def plan(s, a, c, n):
    # A second way to prepare the same gap. The split uses the initial route.
    d = (2 * a - 1) * c
    base = 30 + 3 * s
    result = {
        u: [(base * (2 if u in (8, 23) else 1), g)]
        for u, g in zip(U[1:-1], (1, 1, 1, 1, 1 + d, 1 - d), strict=True)
        if g
    }
    result[8].append((114 + 6 * s, 1))
    result[23].append((n + 6 * s, 1))
    return result


def stamp(r, h, slot):
    pages = list(r.journal(h))

    def digest():
        return sha256(
            json.dumps(pages, sort_keys=True, separators=(",", ":")).encode()
        ).hexdigest()

    hashes = [digest()]
    credits = [e for e in pages if e["kind"] == "credit"]
    reports = [e["latestForeignCredit"] for e in credits]
    if slot is not None:
        credits[slot - 1]["latestForeignCredit"] = None
        hashes.append(digest())
    return [reports, *hashes]


def acquire():
    A = run_path(str(HERE / "acquire.py"))["A"]
    fund = A["FUND"]
    opts = S["F"]["read"]("fresh")[0][Q["CASE"]][-1]
    _, _, ways = S["setting"](opts)
    apparatus = {
        (pr, h): A["R"]["SWAP"](A["R"]["A"]["apparatus"](pr), h, 19)
        for pr in (False, True)
        for h in (40, 10)
    }

    def run(key, h, reverse):
        pr, s, a, c, n = key
        app, idx = apparatus[pr, h]
        bank = S["prepare"](
            A, app, idx, opts, ways.index(3 if a else 10), True, reverse
        )
        x, y = int(idx[19]), int(idx[40])
        todo = plan(s, a, c, n)
        extras = {int(idx[u]): sum(g for _, g in seq) for u, seq in todo.items()}
        r = A["N"]["reserve"](bank, {x: 600, y: 600, **extras})
        offset = (19 - int(r.progress[0])) % 2
        fund(r, {x: 600}, limit=1 + offset, reverse=reverse)
        assert r.debit[x] == 3 and r.debit[y] == 0
        pay, log = {y: 600}, []
        cut = None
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
            if step == 2 * (48 + 4 * s):
                assert not pay and set(todo) == {8, 23}
                cut = [len(r.words(int(idx[u]))) for u in U]
            if not todo:
                break
        assert cut and step < 399
        fund(r, pay, limit=400 - step, reverse=reverse)
        assert r.debit[x] == r.debit[y] == 600 and not r.remaining
        assert all(r.funding_log[int(idx[u]), j] == (g,) for u, j, g in log)
        raw = [r.words(int(idx[u])).tobytes().hex() for u in U]
        if h == 10:
            return log, raw, cut, stamp(r, x, None)
        return log, raw, cut, stamp(r, x, 42 + 2 * s), stamp(r, y, None)

    for key in cases():
        pair = run(key, 40, False)
        assert pair == run(key, 40, True)
        alt = run(key, 10, False)
        assert alt == run(key, 10, True) and pair[:3] == alt[:3]
        yield [*key, *pair, alt[-1]]


def records():
    data = decompress(OUT.read_bytes())
    assert sha256(data).hexdigest() == DIGEST
    rows = json.loads(data)
    assert [tuple(row[:5]) for row in rows] == list(cases())
    if "--native" in sys.argv:
        assert list(acquire()) == rows
    return rows


def carry(pr, words):
    # All receipts in these prefixes have their matched issue present.
    links = P["G"]["ROUTES"](pr, words)
    known = [[0, 0] for _ in U]
    incoming = [0] * len(U)
    tape = [[] for _ in U]
    pending = sum(map(len, words))
    while pending:
        old = pending
        for i, word in enumerate(words):
            while len(tape[i]) < len(word):
                pos = len(tape[i])
                if word[pos] >= 3:
                    j, v, z = links[i][incoming[i]]
                    assert j == pos
                    if z >= len(tape[v]):
                        break
                    incoming[i] += 1
                    for d, home in enumerate((19, 40)):
                        if U[i] == home:
                            known[i][d] = incoming[i]
                        else:
                            known[i][d] = max(known[i][d], tape[v][z][d])
                tape[i].append(tuple(known[i]))
                pending -= 1
        assert pending < old
    return tuple(map(tuple, known))


def certificate(pr, a, log, words):
    # Reconstruct the part needed for subsequent contacts from signed prefixes.
    budgets = [601, 1, 1, 1, 1, 1 - a, 1 + a, 601]
    doors = (0, 1, 1, 0, 0, 0, 1, 0)
    for u, k, g in log:
        i = U.index(u)
        if k < len(words[i]):
            budgets[i] += g
    assert sum(budgets) == 1214
    keys = []
    for i, word in enumerate(words):
        issued = [op for op in word if op < 3]
        assert max(word) < 6 and issued == [
            (doors[i] + j) % 3 for j in range(len(issued))
        ]
        k = len(word) - len(issued)
        stock = budgets[i] + k - len(issued)
        counts = tuple(word.count(x) for x in range(6))
        keys.append((stock, (doors[i] + len(issued)) % 3, k, counts))
    return tuple(keys), carry(pr, words)


def verify_log(log, words, orders):
    for u, k, g in log:
        w = words[U.index(u)]
        n, size = orders[u].pop(0)
        start = S["receipt"](w, n)
        assert g == size and start <= k and w[k] < 3
        assert all(op >= 3 for op in w[start:k])
    assert not any(orders.values())


def read(row, first):
    p, s, a, c, n, log, raw, cut, m19, m40, alt = row
    b = tuple(map(bytes.fromhex, raw))
    verify_log(log, b, plan(s, a, c, n))
    assert P["reports"](p, b, [40, 10]) == [m19[0], alt[0]]
    assert P["G"]["REPORTS"](p, b) == [m40[0], m19[0]]
    g = S["sample"](b[5], 10, 54 + 3 * s, check_rates=True)
    assert S["sample"](b[5], 10, 18, check_rates=True) == 1 + 2 * a
    assert g == 1 + 2 * (a ^ c)
    for k in (80, 96):
        assert S["sample"](b[5], 10, k + 3 * s, check_rates=True) == g
    # Test the short local forecasts without sponsor reports.
    j = Q["short"](S["turns"](b[0])) + 1
    assert j == 21 + 2 * s
    z = S["receipt"](b[4], 117 + 6 * s)
    v = S["receipt"](b[6], 61 + 3 * s)
    assert b[4][z] == 0
    to10 = b[4].index(1, z)
    to40 = b[4].index(0, z + 1)
    k = sum(op >= 3 for op in b[4][z:to10])
    other = sum(op >= 3 for op in b[4][z:to40])
    late = int(b[4][z + 5] >= 3)
    signal = int(all(op >= 3 for op in b[4][z + 1 : z + 4]))
    assert (k, other) == (
        (0, 3) if n == 117 else (3, 3) if g == 1 else (2, 2 + 2 * int(n == 120))
    )
    assert (signal, late) == (k == 3, other == 4)
    assert (b[6][v] >= 3) == signal
    assert signal == (n > 117 and g == 1)
    assert late == (n == 120 and g == 3)
    links = P["G"]["ROUTES"](p, b)
    for u, pos, target, last in (
        (4, to10, 0, j + 21),
        (4, to40, 7, j + 20),
        (6, v, 0, j + 21),
        (4, z + 3, 0, j + 21),
        (4, z + 5, 7, j + 20),
    ):
        assert first(b, links, pos, u)[target] <= last
    assert L["last"](b, links, j + 21) == (78 + 4 * s + signal, 40 + 2 * s + signal)
    assert m19[0][j + 20] == 40 + 2 * s + signal
    assert S["turns"](b[7])[j + 19] == 78 + 4 * s + late
    assert alt[0][1] == 3 * (1 - a)
    assert alt[0][j - 1] == 32 + 3 * s - 2 * (a ^ c)
    small = tuple(w[:size] for w, size in zip(b, cut, strict=True))
    end = 48 + 4 * s
    assert small[0].count(2) == small[7].count(2) == end
    assert (
        S["gaps"](small[5][: S["receipt"](small[5], 38 + 3 * s)], 10, True)[-1][1] == g
    )
    hits = first(b, links, S["receipt"](b[5], 54 + 3 * s) - 1, 5)
    assert hits[0] == 37 + 2 * s and hits[1] <= 110 + 6 * s and hits[4] <= 109 + 6 * s
    state = certificate(p, a, log, small)
    return g, k, other, signal, late, state


def check(rows):
    first = run_path(str(HERE / "phase_clock.py"))["first_influence"]
    table, init, proof, after = {}, {}, {}, {}
    for r in rows:
        p, s, a, c, n, log, raw, cut, u, v, alt = r
        g, k, other, signal, late, state = read(r, first)
        b = tuple(map(bytes.fromhex, raw))
        assert proof.setdefault((p, s, g), state) == state
        suffix = tuple(w[k:] for w, k in zip(b, cut, strict=True))
        assert after.setdefault((p, s, n, g), suffix) == suffix
        for i, marks in ((0, u[0]), (7, v[0])):
            w = b[i][: cut[i]]
            prefix = w, marks[: sum(op >= 3 for op in w)]
            assert init.setdefault((p, s, i), prefix) == prefix
        # Store the entire journal digests and actual measured streams.
        data = b[0], b[7], u, v
        assert table.setdefault((p, s, n, signal, late), data) == data
    for p, s in product((False, True), SHIFTS):
        assert proof[p, s, 1] != proof[p, s, 3]
        for n in (118, 119):
            z, w = table[p, s, n, 0, 0], table[p, s, n, 1, 0]
            assert z == table[p, s, 117, 0, 0]
            assert z[:2] == w[:2] and z[3] == w[3]
            assert z[2][1] != w[2][1] and z[2][2] == w[2][2]
            assert [
                i + 1
                for i, (k, other) in enumerate(zip(z[2][0], w[2][0], strict=True))
                if k != other
            ] == [42 + 2 * s]
    print(len(rows), "paired settings verified.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check(records())
