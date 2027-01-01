"""Compare two one-unit measurements of a paid phase change at one receiver."""

from gzip import decompress
from hashlib import sha256
from itertools import product, groupby
from pathlib import Path
from runpy import run_path
import json
import sys

HERE = Path(__file__).resolve().parent
S = run_path(str(HERE / "switch.py"))
U = S["U"]
OUT = HERE / "question.json.gz"
SHA = "e6a916fb420ffc5dd4c0de5e22cc1744b22f846921da9ab23531a87adc3cf4b8"
CASE = 146
SHIFTS = (0, 4, 13)
GATES = (131, 132)


def spend(word, u, command, prior):
    if prior is not None:
        return 4 - prior
    if not command:
        return 2
    gap = S["sample"](word, u, 18, u == 10)
    return 3 if gap == (3 if u == 10 else 2) else 1


NEW = (1, 5, 9, 15)
MORE = HERE / "follow_question.json.gz"
FROZEN = "5698cf11c8f0137247a53334e3e11f8a11edf6fc7acac86904443d3c0eb0d28d"


def signal(word):
    # One sponsor input starts each intake. Count completed groups.
    pairs = total = 0
    for incoming, group in groupby(word, lambda c: c >= 3):
        if incoming:
            size = len(tuple(group))
            total += size
            pairs = pairs + 1 if size == 2 else 0
            if pairs == 3:
                return total


def short(turns):
    return next((i for i in range(1, len(turns)) if turns[i] - turns[i - 1] == 1), None)


def acquire(local):
    tools = run_path(str(HERE / "acquire.py"))
    A = tools["A"]
    meter = tools["S"]["M"]
    import numpy as np
    import ctypes

    def stop(r, idx, u):
        ids = {v: int(idx[v]) for v in U}
        h = ids[u]
        cp = meter["clone"](r, ids, space=1000, roster=U)
        cp.front = np.pad(cp.front, ((0, 0), (0, 1000)))
        lab = meter["Lab"](cp, ids)
        request = np.array([h], dtype=np.int32)
        at = len(cp.words(h))
        for count in range(1000):
            rc = lab.engine.mounted(
                ctypes.byref(lab.view),
                cp.a.sink,
                cp.a.bea,
                cp.front.shape[1],
                request.ctypes.data,
                1,
            )
            if rc == 8:
                break
            assert rc == 0
        else:
            raise AssertionError("No refusal")
        word = cp.words(h).tobytes()[at:]
        assert len(word) == count
        return [at, word.hex(), rc]

    menu, _ = S["F"]["read"]("fresh")
    lead, _, _, opts = menu[CASE]
    hand, bits, ways = S["setting"](opts)
    assert lead == 19 and ways == [3, 10] and "".join(map(str, hand)) == "01100010"
    assert bits == [1, 1, 1, 1, 0, 1]
    fund = A["FUND"]

    def trial(idx, bank, s, c, n, rev):
        x, y = int(idx[19]), int(idx[40])
        r = A["N"]["reserve"](
            bank,
            {
                x: 600,
                y: 600,
                int(idx[10]): 4,
                int(idx[3]): 4,
                int(idx[8]): int(bool(n)),
            },
        )
        offset = (19 - int(r.progress[0])) % 2
        fund(r, {x: 600}, limit=1 + offset, reverse=rev)
        assert r.debit[x] == 3 and r.debit[y] == 0
        pay = {y: 600}
        log = []
        bills = {}
        schedule = {
            10: [30 + 3 * s, 66 + 3 * s],
            3: [30 + 3 * s, 66 + 3 * s],
            8: [] if (local or n == 0) else [n + 6 * s],
        }
        last = {}
        unknown = local and bool(n)
        base = None
        for i in range(2, 321):
            fund(r, pay, limit=1, reverse=rev)
            pay = {}
            if unknown:
                seen = signal(r.words(int(idx[8])).tobytes())
                if seen is not None:
                    schedule[8] = [seen + (n - 63)]
                    unknown = False
            for u, targets in schedule.items():
                h = int(idx[u])
                if targets and r.credit[h] >= targets[0]:
                    targets.pop(0)
                    w = r.words(h).tobytes()
                    price = 1 if u == 8 else spend(w, u, c, last.get(u))
                    last[u] = pay[h] = price
                    log.append([u, len(w), price])
            if base is None:
                start = short(S["turns"](r.words(x).tobytes()))
                if start is None:
                    continue
                base = start + 1
            cut = int(r.credit[x]) - base + 21
            if cut in (44, 49) and cut not in bills:
                bills[cut] = stop(r, idx, 19)
            if not unknown and not any(schedule.values()) and len(bills) == 2:
                break
        assert i < 320 and len(log) == 4 + bool(n) and base == 21 + 2 * s
        fund(r, pay, limit=320 - i, reverse=rev)
        assert r.debit[x] == r.debit[y] == 480 and not r.remaining
        for u, pos, cost in log:
            assert r.funding_log[int(idx[u]), pos] == (cost,)
        raw = [r.words(int(idx[u])).tobytes().hex() for u in U]
        marks = [r.front[j, : int(r.credit[h])].tolist() for j, h in enumerate((y, x))]
        pages = list(r.journal(x))
        cuts = [i + 1 for i, e in enumerate(pages) if e["kind"] == "credit"]
        assert [pages[i - 1]["latestForeignCredit"] for i in cuts] == marks[1]
        assert not pages[0]["labels"]
        assert [
            e["grantsSincePrevious"] for e in pages if "grantsSincePrevious" in e
        ] == [[600]]
        hashes = [
            sha256(
                json.dumps(pages[:pos], sort_keys=True, separators=(",", ":")).encode()
            ).hexdigest()
            for pos in (
                cuts[42 + 2 * s],
                cuts[43 + 2 * s],
                cuts[47 + 2 * s],
                cuts[48 + 2 * s],
                len(pages),
            )
        ]
        return [log, raw, marks, hashes, [bills[44], bills[49]]]

    for pr in (False, True):
        app, idx = A["R"]["SWAP"](A["R"]["A"]["apparatus"](pr), 40, 19)
        for a in (0, 1):
            banks = [
                S["prepare"](A, app, idx, opts, ways.index(3 if a else 10), True, rev)
                for rev in (False, True)
            ]
            for s, c, n in product(
                SHIFTS + NEW if local else SHIFTS,
                (0, 1),
                (*GATES, 0, 122) if local else GATES,
            ):
                data = trial(idx, banks[0], s, c, n, False)
                assert data == trial(idx, banks[1], s, c, n, True)
                yield [pr, s, a, c, n, *data]


def native():
    for local, path in ((False, OUT), (True, MORE)):
        rows = list(acquire(local))
        if local:
            assert [r for r in rows if r[1] in SHIFTS and r[4] in GATES] == read(
                OUT, SHA
            )
            rows = [r for r in rows if r[1] in NEW or r[4] not in GATES]
        data = json.dumps(rows, separators=(",", ":")).encode()
        print(len(rows), sha256(data).hexdigest(), flush=True)
        assert decompress(path.read_bytes()) == data


def read(path, key):
    data = decompress(path.read_bytes())
    assert sha256(data).hexdigest() == key
    return json.loads(data)


def cut_at(w, k):
    j = S["receipt"](w, k)
    while j < len(w) and w[j] >= 3:
        j += 1
    return j


def verify(r):
    pr, s, a, c, n, log, raw, marks, digests, bills = r
    words = tuple(map(bytes.fromhex, raw))
    assert S["F"]["R"]["C"]["reports"](pr, words) == marks
    for u, word in zip(U, words, strict=True):
        issued = tuple(z for z in word if z < 3)
        assert all(y == (x + 1) % 3 for x, y in zip(issued, issued[1:]))
        if u in (19, 40):
            assert issued == (0, 1, 2) * 160
    w = words[5]
    assert S["sample"](w, 10, 18, check_rates=True) == 1 + 2 * a
    for u in (10, 3):
        book = words[U.index(u)]
        costs = [g for g in log if g[0] == u]
        first = spend(book, u, c, None)
        assert costs == [
            [u, cut_at(book, 30 + 3 * s), first],
            [u, cut_at(book, 66 + 3 * s), 4 - first],
        ]
    assert sum(x[2] for x in log if x[0] != 8) == 8
    x = a ^ c
    assert S["sample"](w, 10, 54 + 3 * s, check_rates=True) == 1 + 2 * x
    relay = words[1]
    base = signal(relay)
    assert base == 63 + 6 * s
    p = [g for g in log if g[0] == 8]
    assert p == ([[8, cut_at(relay, base + n - 63), 1]] if n else [])
    assert len(log) == 4 + bool(n)
    t = S["turns"](words[0])
    other = S["turns"](words[-1])
    j = short(t)
    z = 2 * s
    assert j == short(other) == 20 + z
    assert other[j + 2] == 44 + 4 * s and marks[0][j + 2] == 19 + z + x
    assert marks[0][j + 2] - marks[0][j + 1] == x
    paid = []
    for k, (pos, extra, rc) in zip((j + 23, j + 28), bills, strict=True):
        assert pos == S["receipt"](words[0], k + 1) and rc == 8
        issues = bytes.fromhex(extra)
        assert all(x == i % 3 for i, x in enumerate(issues))
        assert len(issues) == 600 + k + 1 - 3 * t[k]
        paid.append(len(issues))
    early = (n == 131 and not x) or n == 122
    assert t[j + 23] == 88 + 4 * s - int(early) and marks[1][j + 23] == 43 + z
    assert t[j + 28] == 96 + 4 * s + int(not n)
    assert marks[1][j + 28] == 48 + z - (a if n else 1)
    if n in GATES:
        assert t[j + 23] - t[j + 22] == 2 - int(early)
        assert marks[1][j + 28] - marks[1][j + 27] == 1 - a
        assert paid == [380 + 3 * int(early) - 10 * s, 361 - 10 * s]
        # Which intake includes the 44th (shifted) issue from 8 to 19?
        count = 0
        reached = []
        for incoming, group in groupby(relay, lambda b: b >= 3):
            if incoming:
                count += len(tuple(group))
                if 129 < count - 6 * s <= 134:
                    reached.append(count - 6 * s)
        assert reached == ([130, 133] if x else [131, 134])
        issue = [k for k, b in enumerate(relay) if b == 0][j + 23]
        intake = sum(b >= 3 for b in relay[: p[0][1]])
        assert p[0][1] <= issue and intake == sum(b >= 3 for b in relay[:issue])
        assert intake - 6 * s == (133 if x else n + 2 * int(n == 132))
    if n == 122:
        assert marks[1][j + 24] == 43 + z + int(a == c == 0)
    cuts = tuple(S["receipt"](words[0], k + z) for k in (43, 44, 48, 49))
    book = tuple(
        (words[0][:q], tuple(marks[1][: k + z]))
        for q, k in zip(cuts, (43, 44, 48, 49), strict=True)
    )
    return book + ((words[0], tuple(marks[1])),), digests, paid


def records():
    rows = read(OUT, SHA) + read(MORE, FROZEN)
    result = {tuple(r[:5]): r for r in rows}
    assert len(result) == len(rows) == 224
    return result


def check():
    panel = records()
    for pr, s in product((False, True), SHIFTS + NEW):
        cases = {
            (a, c, n): verify(panel[pr, s, a, c, n])
            for a, c, n in product((0, 1), (0, 1), (*GATES, 0, 122))
        }
        for field in (0, 1):
            # Repeat on reconstructed books and full native journal digests.
            streams = {}
            for (a, c, n), v in cases.items():
                word = v[field]
                if n in GATES:
                    flag = a == c and n == 131
                    classes = [0, flag, flag, (flag, a), (flag, a)]
                    for i, label in enumerate(classes):
                        assert streams.setdefault((i, label), word[i]) == word[i]
            for i, count in enumerate((1, 2, 2, 4, 4)):
                assert len({w for (j, label), w in streams.items() if i == j}) == count
            for n, k in ((0, 1), (122, 3), (131, 4), (132, 2)):
                assert (
                    len({v[field][-1] for key, v in cases.items() if key[-1] == n}) == k
                )
    print(
        "112 active histories, 112 controls. Full books and 448 stopped purchases verified."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    if "--native" in sys.argv:
        native()
    check()
