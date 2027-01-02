"""An intervention between two seven-pilot measurements. See PHASE_TURN.md."""

from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "pilot.py"))
P = LAB["P"]
FILE = HERE / "phase_turn.json.gz"
DIGEST = "06932bc6a558342a5a9dfd88d76f5f92ad52e73ca094bd2d0ad9c437336207db"
# The final preparation at each instrument is a transfer control.
MENU = {
    11: [(0, 25), (2, 29), (34, 37, 29), (2, 10, 6)],
    17: [(2, 10, j) for j in (3, 28, 12, 31, 24)],
}


def cases():
    for u, menu in MENU.items():
        for prep in menu:
            for n in (0, 1 if u == 11 else 2):
                yield u, list(prep), n


def acquire(back):
    source = run_path(str(LAB["TR"] / "acquire.py"))
    a, law = source["A"], source["LAB"]
    out = []
    for rev in (False, True):
        base = law["Settlement"](
            law["prepare"](0, placement=1, stock=4, seed=1744, reverse_priority=rev)
        ).advance(reverse=back)
        cold = a["since"](base, [0] * 38)
        rows = []
        for u, prep, n in cases():
            bank = law["reserve"](base, prep + [1, 0] * 300 + [32] * 2 + [u] * n)

            def pay(batch=(), limit=-1):
                law["advance_reserved"](bank, batch, limit=limit, reverse=back)

            for v in prep:
                pay([v])
                assert bank.settled
            start = a["cut"](bank)
            initial = bank.credit.copy()
            pay([1] * 300, 0)
            grants = {0: (2, 300), 32: (54, 2), u: (113 if u == 11 else 210, n)}
            while grants:
                assert not bank.settled
                pay(limit=1)
                for v, (when, units) in list(grants.items()):
                    end = int(bank.credit[v] + bank.debit[v])
                    count = int(bank.credit[v] - initial[v])
                    if v == 11:
                        pilot = 251 + list(base.a.priority[v]).index(0)
                        count = bank.words(v)[start[v] :].tobytes().count(pilot)
                    if count >= when:
                        if v == u:
                            cut = int(end - start[v])
                        if units:
                            pay({v: units}, 0)
                            assert bank.funding_log[v, end] == (units,)
                        del grants[v]
            pay()
            assert bank.settled and not bank.remaining
            rows.append([u, prep, n, cut, a["since"](bank, start)])
        out.append([rev, cold, rows])
    return json.dumps(out, separators=(",", ":"), sort_keys=True).encode()


def rotate(w, k):
    return w[k:] + w[:k]


def read(g, j):
    a, b, counts = LAB["measured"](g, j)
    assert sum(a) == sum(b) == 4
    assert counts == tuple(1 + x + y for x, y in zip(a, b))
    pilot = g.got[11][0][7 * j : 7 * j + 8]
    w = g.rows[11]

    def first(i):
        while i > 1 and w[i - 2] >= 251:
            i -= 1
        return i - 1

    for lo, hi, n in zip(pilot, pilot[1:], counts):
        window = w[first(lo) : first(hi)]
        assert len(window) == 2 * n and all(x >= 251 for x in window[:n])
        assert all(x < 251 for x in window[n:]) and len(set(window[n:])) == n
    return tuple("".join(map(str, row)) for row in (a, b, counts))


def turn(a, b):
    (k,) = (i for i in range(7) if rotate(a, i) == b)
    return k


def response(a, b):
    return "".join(str(1 + int(x) + int(y)) for x, y in zip(a, b, strict=True))


def fringe():
    # The original triples were available when we selected this test.
    raw = decompress((HERE / "pilot.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == LAB["RAW"]
    for rev, cold, rows in json.loads(raw):
        slots, _, _ = P["X"]["initial"](1744, rev, cold)
        curve = {}
        for prep, changed, _, _, pages in rows:
            if changed or len(prep) != 3:
                continue
            g = P["L"]["Books"](slots, pages)
            a, b, _ = LAB["measured"](g, 15)
            if not all(rotated(w) for w in (a, b)):
                continue
            d = turn(a, b)
            c = LAB["measured"](g, 18)[2].count(3)
            assert curve.setdefault(d, c) == c
        assert [curve[k] for k in range(7)] == [4, 1, 3, 2, 2, 3, 1]


def rotated(w):
    return any(rotate("0101011", k) == "".join(map(str, w)) for k in range(7))


def check(raw):
    assert sha256(raw).hexdigest() == DIGEST
    fringe()
    for (rev, cold, rows), expected in zip(json.loads(raw), (False, True), strict=True):
        assert rev == expected
        slots, _, _ = P["X"]["initial"](1744, rev, cold)
        shifts, records = {}, {}
        for (u, prep, n, cut, pages), case in zip(rows, cases(), strict=True):
            assert (u, prep, n) == case
            g = P["L"]["Books"](slots, pages)
            assert all(248 <= x <= 253 for w in g.rows for x in w)
            before, after = read(g, 15), read(g, 18)
            w = g.rows[u]
            assert w[cut - 1] >= 251 and w[cut] < 251
            if u == 11:
                assert g.got[u][0][112] == cut
            else:
                assert sum(x >= 251 for x in w[:cut]) == 210
                assert sum(x < 251 for x in w[:cut]) < 210
            left, right = g.bracket(u, cut, admit=True)
            assert left[11] >= g.got[11][0][112]
            assert all(rotated(x) for x in before[:2] + after[:2])
            if not n:
                assert before == after
                old = w[:cut], before
                continue
            assert right[11] < g.got[11][0][126]
            assert old == (w[:cut], before)
            if tuple(prep) == MENU[u][0]:
                shifts[u] = tuple(turn(x, y) for x, y in zip(before[:2], after[:2]))
            a, b = (rotate(x, k) for x, k in zip(before[:2], shifts[u]))
            prediction = a, b, response(a, b)
            if tuple(prep) == MENU[u][-1]:
                assert prediction[2].count("3") == 1
                assert after[2].count("3") == (2 if u == 11 else 3)
            else:
                assert prediction == after
            records[tuple(prep)] = before, after
            print(rev, prep, cut, before, prediction, after)
        assert shifts == {11: (2, 4), 17: (2, 6)}
        for site, menu in MENU.items():
            (a, b, c), (x, y, z) = (records[p][0] for p in menu[:2])
            assert (a, b, c) == (y, x, z)
            assert [records[p][1][2].count("3") for p in menu[:2]] == (
                [1, 3] if site == 11 else [2, 3]
            )
        assert records[0, 25][0] == records[2, 10, 6][0]


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--native"], ["--record"]):
        raise SystemExit("Use assertions. Optional --native or --record.")
    if sys.argv[1:]:
        raw = acquire(False)
        assert acquire(True) == raw
        print(len(raw), sha256(raw).hexdigest())
        if sys.argv[1] == "--record":
            with FILE.open("xb") as f:
                f.write(compress(raw, mtime=0))
        assert raw == decompress(FILE.read_bytes())
    check(decompress(FILE.read_bytes()))
