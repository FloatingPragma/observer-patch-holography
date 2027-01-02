"""Test what observer 19 learns with three different registrations on matched copies."""

from gzip import decompress
from hashlib import sha256
from itertools import product
from pathlib import Path
from runpy import run_path
import json
import sys

HERE = Path(__file__).resolve().parent
G = run_path(str(HERE / "eight.py"))
Q, S, U = G["Q"], G["S"], G["U"]
OUT = HERE / "selector.json.gz"
DIGEST = "413a25e5eeeb8fea37932e0878e1635cc1235167012a11c58232eeb40ebdc5b9"
SHIFTS = (0, 6, 17, 19, 22)
PEERS = (8, 40, 10)


def cases():
    # 0 omits the relay purchase. The fixed switch differs only on route 1.
    for pr, s, a, c in product((False, True), SHIFTS, (0, 1), (0, 1)):
        for wait in (69, 68, 0):
            yield pr, s, a, c, wait, False
            if a and c and wait != 68:
                yield pr, s, a, c, wait, True


def price(w, u, c, last, fixed):
    if fixed:
        if last is not None:
            return 4 - last
        return (1 if u == 10 else 3) if c else 2
    return Q["spend"](w, u, c, last)


def journal(r, idx, log):
    raw = [r.words(int(idx[u])).tobytes().hex() for u in U]
    assert all(r.funding_log[int(idx[u]), j] == (g,) for u, j, g in log)
    pages = list(r.journal(int(idx[19])))
    assert [e["grantsSincePrevious"] for e in pages if "grantsSincePrevious" in e] == [
        [600]
    ]
    assert len(pages) == 1 + len(bytes.fromhex(raw[0]))
    return (
        log,
        raw,
        [
            [e["latestForeignCredit"] for e in pages if "latestForeignCredit" in e],
            sha256(
                json.dumps(pages, sort_keys=True, separators=(",", ":")).encode()
            ).hexdigest(),
        ],
    )


def acquire():
    A = run_path(str(HERE / "acquire.py"))["A"]
    settings = {
        (p, h): A["R"]["SWAP"](A["R"]["A"]["apparatus"](p), h, 19)
        for p in (False, True)
        for h in PEERS
    }
    menu, _ = S["F"]["read"]("fresh")
    opts = menu[Q["CASE"]][-1]
    _, _, ways = S["setting"](opts)
    fund = A["FUND"]

    def one(row, h, rev):
        pr, s, a, c, wait, fixed = row
        log = []
        app, idx = settings[pr, h]
        assert idx[h] == 0 and idx[19] == app.bea
        bank = S["prepare"](A, app, idx, opts, ways.index(3 if a else 10), True, rev)
        x, y = int(idx[19]), int(idx[40])
        r = A["N"]["reserve"](
            bank,
            {
                x: 600,
                y: 600,
                int(idx[10]): 4,
                int(idx[3]): 4,
                int(idx[8]): int(bool(wait)),
            },
        )
        offset = (19 - int(r.progress[0])) % 2
        fund(r, {x: 600}, limit=1 + offset, reverse=rev)
        assert r.debit[x] == 3 and r.debit[y] == 0
        pay = {y: 600}

        previous = {}
        pulse = None if wait else 0
        for i in range(2, 401):
            fund(r, pay, limit=1, reverse=rev)
            pay = {}
            for u in (10, 3):
                p = int(idx[u])
                target = 30 if u not in previous else 66
                if previous.get(u) != 0 and r.credit[p] >= target + 3 * s:
                    w = r.words(p).tobytes()
                    pay[p] = price(w, u, c, previous.get(u), fixed)
                    log.append([u, len(w), pay[p]])
                    previous[u] = 0 if u in previous else pay[p]
            v = int(idx[8])
            if pulse is None:
                base = Q["signal"](r.words(v).tobytes())
                if base is not None:
                    pulse = base + wait
            if pulse and r.credit[v] >= pulse:
                log.append([8, len(r.words(v)), 1])
                pay[v] = 1
                pulse = 0
            if pulse == 0 and previous == {10: 0, 3: 0}:
                break
        assert i < 400
        fund(r, pay, limit=400 - i, reverse=rev)
        assert not r.remaining and r.debit[x] == r.debit[y] == 600
        return journal(r, idx, log)

    for key in cases():
        marks = []
        expected = None
        for h in PEERS:
            trial = one(key, h, False)
            assert trial == one(key, h, True)
            log, raw, info = trial
            if marks:
                assert (log, raw) == expected
            else:
                expected = log, raw
            marks.append(info)
        yield [*key, log, raw, marks]


def records():
    data = decompress(OUT.read_bytes())
    assert sha256(data).hexdigest() == DIGEST
    rows = json.loads(data)
    assert [tuple(r[:6]) for r in rows] == list(cases())
    if "--native" in sys.argv:
        assert list(acquire()) == rows
    return rows


def reports(pr, books, peers):
    """Follow the signed orders, carrying the largest known counts by payment."""
    links = G["ROUTES"](pr, books)
    slots = [U.index(h) for h in peers]
    sent = [[] for _ in U]
    seen = [[0] * len(peers) for _ in U]
    received = [0] * len(U)
    result = []
    pending = sum(map(len, books))
    while pending:
        before = pending
        for u, w in enumerate(books):
            while len(sent[u]) < len(w):
                i = len(sent[u])
                if w[i] >= 3:
                    j, v, z = links[u][received[u]]
                    assert j == i
                    if len(sent[v]) <= z:
                        break
                    received[u] += 1
                    for d, home in enumerate(slots):
                        if home == u:
                            seen[u][d] = received[u]
                        else:
                            seen[u][d] = max(seen[u][d], sent[v][z][d])
                    if u == 0:
                        result.append(tuple(seen[u]))
                sent[u].append(tuple(seen[u]))
                pending -= 1
        assert pending < before
    return [list(column) for column in zip(*result, strict=True)]


def predict(k, j=None, a=None, x=None):
    """Turn and both alternative reports at receipt k. Use the first short gap once seen."""
    r40 = max(0, 2 * (k // 2) - 1)
    if j is None or k < j:
        return 2 * k + 1, 3 * k + int(k % 2 == 0), r40
    t = k - j
    turn = 2 * k - (t >= 24) - (t >= 25)
    r8 = 3 * k - (t >= 25)
    if t == 23:
        r8 += 2 - x
    if 24 <= t <= 27:
        r40 = j + (22, 22, 24, 26)[t - 24]
    if t >= 28 and not a:
        r40 = k - 1
    return turn, r8, r40


def translate(word, stream):
    # Register 10. Use only what 19 has heard so far.
    j = a = x = None
    turn = issues = k = 0
    for code in word:
        if code < 3:
            assert code == issues % 3
            issues += 1
            continue
        assert code == 3 and issues % 3 == 0
        k += 1
        if k == 2:
            assert stream[1] in (0, 3)
            a = int(stream[1] == 0)
        if j is None and issues // 3 - turn == 1:
            j = k
            x = 3 * (j // 2) + 1 - stream[k - 1]
            assert x in (0, 1)
        turn = issues // 3
        yield predict(k, j, a, x)
    assert issues == 600 and k == len(stream)


def check(rows):
    full = {}
    counts = 0
    for pr, s, a, c, wait, fixed, log, raw, marks in rows:
        b = tuple(map(bytes.fromhex, raw))
        t = S["turns"](b[0])
        j = Q["short"](t) + 1
        assert j == 21 + 2 * s
        assert [v[0] for v in marks] == reports(pr, b, PEERS)
        v, w, z = [item[0] for item in marks]
        x = a ^ c
        assert S["sample"](b[5], 10, 18, check_rates=True) == 1 + 2 * a
        assert S["sample"](b[5], 10, 54 + 3 * s, check_rates=True) == 1 + 2 * x
        if wait == 0:
            assert S["sample"](b[5], 10, 86 + 3 * s, check_rates=True) == 1 + 2 * a
        for u in (10, 3):
            first, second = [(pos, g) for home, pos, g in log if home == u]
            word = b[U.index(u)]
            assert first[1] == price(word[: first[0]], u, c, None, fixed)
            assert first[1] + second[1] == 4
        pulse = [(pos, g) for home, pos, g in log if home == 8]
        if wait:
            ((pos, g),) = pulse
            target = Q["signal"](b[1][:pos]) + wait
            assert g == 1 and pos >= S["receipt"](b[1], target)
            assert all(ch >= 3 for ch in b[1][S["receipt"](b[1], target) : pos])
        else:
            assert not pulse
        if fixed:
            assert a == c == 1
            assert (t[j + 2] - t[j + 1], v[j + 22]) == (1, 132 + 6 * s)
            assert t[j + 22] - t[j + 21] == 1
            continue
        assert t[j + 2] - t[j + 1] == 2
        if wait == 69:
            assert z[1] == 3 * (1 - a) and z[j - 1] == 31 + 3 * s - x
            assert v[j + 22] == 134 + 6 * s - x and w[j + 27] == 48 + 2 * s - a
            assert list(translate(b[0], z)) == list(zip(t, v, w, strict=True))
            counts += len(t)
        assert t[j + 22] - t[j + 21] == (1 + x if wait == 68 else 2)
        labels = (x, (a, x) if wait == 68 else a if wait else None, (a, x))
        for i, label in enumerate(labels):
            value = b[0], tuple(marks[i][0]), marks[i][1]
            at = full.setdefault((s, wait, i), {})
            assert at.setdefault(label, value) == value
    for (s, wait, i), data in full.items():
        assert (
            len(data)
            == len({v[2] for v in data.values()})
            == (2, {0: 1, 68: 4, 69: 2}[wait], 4)[i]
        )
    print(
        len(rows), "settings with three registrations.", counts, "translated returns."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check(records())
