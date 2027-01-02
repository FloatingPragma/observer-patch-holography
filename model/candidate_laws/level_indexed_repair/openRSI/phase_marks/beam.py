"""A spare issue at 23. Count it, then spend it on a matched copy."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys


HERE = Path(__file__).resolve().parent
F = run_path(str(HERE / "five.py"))
T, C, U, IDS, EX = (F[i] for i in ("T", "C", "U", "IDS", "EX"))
ARCHIVE = HERE / "beam.json.gz"
DIGEST = "8f272a4004cad26d503c7c5ec2496f14af8abc68a16f9d8c87957973f217c858"


def slots(row, uneven):
    _, s, _, _, n, _ = row[:6]
    for i in range(3):
        if uneven:
            h = ((0, 7, 30), (0, 21, 34))[n][i]
            k = ((0, 4, 16), (0, 12, 18))[n][i]
        else:
            h, k = (4 * n - 1) * i, 2 * n * i
        yield 78 + 4 * s + h, 42 + 2 * s + k


def burst(row, h):
    """Sponsor count at 23. Return prefix through the next burst and spare."""
    p, log = row[0], row[6]
    w = bytes.fromhex(row[7][4])
    donor = 3 if p else 5
    i = [n for n, c in enumerate(w, 1) if c == donor][h - 1]
    while w[i] >= 3:
        i += 1
    j = i
    while w[j] < 3:
        j += 1
    assert w[:j].count(donor) == h and 1 <= j - i <= 3
    grants = sum(v for u, at, v in log if u == 23 and at < j)
    assert not any(u == 23 and at == j for u, at, v in log)
    spare = grants + 2 * sum(c >= 3 for c in w[:j]) - j
    assert spare in (0, 1)
    if spare:
        assert w[i:j] == bytes([1, 2, 0])
    return j, spare


def excess(row, k):
    return row[8][0][k - 1] - (k - 2)


def counts(rows):
    totals = Counter()
    for uneven, panel in (
        (False, rows + C["records"]()),
        (True, U["records"](T)),
    ):
        for r in panel:
            for h, k in slots(r, uneven):
                j, spare = burst(r, h)
                assert spare == excess(r, k)
                totals[spare] += 1
    assert totals == {0: 1648, 1: 464}
    # Different preparations with the later two-reading instrument.
    filename = EX / "two_readings.json.gz"
    data = decompress(filename.read_bytes())
    assert sha256(data).hexdigest() == (
        "30251170b43298fcbcd99198dc8603ec7d034cbc3ab37ac8ed466e6fff42b2b5"
    )
    control = Counter()
    for r in json.loads(data):
        s = r[1]
        _, spare = burst(r, 78 + 4 * s)
        control[spare, excess(r, 42 + 2 * s)] += 1
    assert control == {(0, 0): 160, (0, 1): 64, (1, 1): 64}
    print("Three-probe spare", dict(totals), "control (spare, report)", dict(control))


def tests(rows):
    for r in rows:
        p, s, a, c, n, bits = r[:6]
        if n == 2 and bits == "111" and s == 7 * a:
            for mask in range(8) if a == c else (0, 7):
                yield r, mask


def acquire(rows):
    import ctypes
    import numpy as np

    source = run_path(str(EX / "acquire.py"))
    A, meter = source["A"], source["S"]["M"]
    fund, Q, S = A["FUND"], T["Q"], T["S"]
    opts = S["F"]["read"]("fresh")[0][Q["CASE"]][-1]
    _, _, ways = S["setting"](opts)
    settings = {
        p: A["R"]["SWAP"](A["R"]["A"]["apparatus"](p), 40, 19) for p in (False, True)
    }
    starts = {}

    def trial(row, mask, rev):
        # Same preparation and grants as three_probes.py. The sole addition
        # is one mounted request on each selected local cut, no new grant.
        pr, s, a, c, n, bits = row[:6]
        app, idx = settings[pr]
        if (pr, a, rev) not in starts:
            starts[pr, a, rev] = S["prepare"](
                A, app, idx, opts, ways.index(3 if a else 10), True, rev
            )
        bank = starts[pr, a, rev]
        ids = {u: int(idx[u]) for u in IDS}
        x, y, h, b = map(ids.get, (19, 40, 23, 10))
        todo = T["plan"](s, a, c, n, bits)
        extras = {ids[u]: sum(v for _, v in seq) for u, seq in todo.items()}
        z = A["N"]["reserve"](bank, {x: 600, y: 600, **extras})
        fund(z, {x: 600}, limit=1 + (19 - int(z.progress[0])) % 2, reverse=rev)
        assert z.debit[x] == 3 and z.debit[y] == 0
        pay, log, trials, bills = {y: 600}, [], [], []
        marks = list(slots(row, False))
        donor = 3 if pr else 5
        req = np.array([h], dtype=np.int32)
        lab = meter["Lab"](z, ids)
        for step in range(2, 400):
            pre = int(z.debit[h])
            fund(z, pay, limit=1, reverse=rev)
            pay = {}
            i = len(trials)
            if i < 3 and z.debit[h] > pre:
                w = z.words(h).tobytes()
                if w.count(donor) == marks[i][0]:
                    # Observe 23's payment burst, then stop before any new receipt.
                    assert w[-1] < 3
                    rc, ticket = None, None
                    if mask & (1 << i):
                        rc = lab.engine.mounted(
                            ctypes.byref(lab.view),
                            z.a.sink,
                            z.a.bea,
                            z.front.shape[1],
                            req.ctypes.data,
                            1,
                        )
                        assert rc in (0, 8)
                        if rc == 0:
                            ticket = lab.ticket(23)
                    trials.append([len(w), rc, ticket])
            for u in list(todo):
                j = ids[u]
                t, g = todo[u][0]
                if z.credit[j] >= t:
                    pay[j] = g
                    log.append([u, len(z.words(j)), g])
                    todo[u].pop(0)
                    if not todo[u]:
                        del todo[u]
            if len(bills) < 3 and z.credit[x] == marks[len(bills)][1]:
                bills.append(Q["stop"](meter, z, idx, 19))
            if len(bills) == len(trials) == 3 and not todo:
                fund(z, pay, limit=400 - step, reverse=rev)
                break
        assert not z.remaining and z.debit[x] == z.debit[y] == 600
        raw = [z.words(ids[u]).tobytes().hex() for u in IDS]
        rep = [T["D"]["stamp"](z, j, None) for j in (x, y)]
        return [row[:6], mask, trials, log, raw, *rep, bills]

    for row, mask in tests(rows):
        data = trial(row, mask, False)
        assert data == trial(row, mask, True)
        yield data


def check(rows, fresh):
    totals = Counter()
    for (base, mask), run in zip(tests(rows), fresh, strict=True):
        key, command, trials, log, raw, r19, r40, bills = run
        p, s, a, c, n, bits = key
        assert (key, command, log, r40, bills) == (
            base[:6],
            mask,
            base[6],
            base[9],
            base[10],
        )
        old = list(map(bytes.fromhex, base[7]))
        words = list(map(bytes.fromhex, raw))
        assert [sorted(w) for w in words] == [sorted(w) for w in old]
        assert C["G"]["REPORTS"](p, words) == [r40[0], r19[0]]
        links = C["G"]["ROUTES"](p, words)
        changed = [u for u, x, y in zip(IDS, words, old, strict=True) if x != y]
        want = base[8][0].copy()
        for i, ((h, k), (at, rc, ticket)) in enumerate(
            zip(slots(base, False), trials, strict=True)
        ):
            j, spare = burst(base, h)
            assert at == j and spare == int(a == c)
            assert rc == ((0 if spare else 8) if mask & (1 << i) else None)
            totals[rc] += 1
            if rc == 0:
                slot = 3 if p else 4
                assert ticket[:4] == [23, 10, 1, slot]
                assert ticket[4] == sum(b < 3 for b in words[4][: at + 1])
                rec, who, pos = links[5][ticket[5] - 1]
                assert who == 4 and pos == at and words[5][rec] == slot
                assert words[4][at : at + 2] == bytes([1, 3 if p else 5])
                assert old[4][at : at + 2] == bytes([3 if p else 5, 1])
                want[k - 1] -= 1
            else:
                assert ticket is None
            assert T["D"]["L"]["last"](words, links, k) == (
                h + spare - int(rc == 0),
                want[k - 1],
            )
        assert want == r19[0]
        assert changed == ([23, 10, 3] if want != base[8][0] else [])
        assert (r19[1] == base[8][1]) == (want == base[8][0])
    assert len(fresh) == 40 and totals == {0: 48, 8: 12, None: 60}
    print(len(fresh), "settings. Requested successes, refusals, skipped", dict(totals))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    rows = T["records"]()
    counts(rows)
    if "--reacquire" in sys.argv:
        fresh = list(acquire(rows))
        data = json.dumps(fresh, separators=(",", ":")).encode()
        print(sha256(data).hexdigest())
        assert data == decompress(ARCHIVE.read_bytes())
    else:
        data = decompress(ARCHIVE.read_bytes())
    check(rows, json.loads(data))
    assert sha256(data).hexdigest() == DIGEST
