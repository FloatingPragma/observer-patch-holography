"""Select identical relay histories and ask a new question on local receipt 93."""

from collections import Counter, defaultdict
from dataclasses import replace
from gzip import decompress
from hashlib import sha256
from itertools import product
from pathlib import Path
from runpy import run_path
import json
import sys

HERE = Path(__file__).resolve().parent
OUT = HERE / "fresh.json.gz"
R = run_path(str(HERE / "readout.py"))
P = R["D"]["P"]
U = P["IDS"]
LANES = [[i for i, v in enumerate(U) if v % 2 == p] for p in range(2)]
DOORS = [[U.index(v) if v != 42 else 8 for v in r] for r in P["NEAR"]]
TESTS = ((0, 0), (8, 16), (23, 16))


def prefix(hand, first, bits):
    # Candidate selection only. Group by both relays' complete incident
    # streams over 18 services per sponsor, then by the continuing configuration.
    h = [0, *hand, 0]
    s = [601, *bits, 601, 0]
    m = [[0, 0] for _ in range(9)]
    z = []
    for t in range(36):
        for u in LANES[(first + t) % 2]:
            k = min(3, max(s[u] - 1, 0))
            for _ in range(k):
                v = DOORS[u][h[u]]
                h[u] = (h[u] + 1) % 3
                if v in (1, 4) or u in (1, 4):
                    z.append((t, u, v, *m[u]))
                s[u] -= 1
                s[v] += 1
                if v in (0, 7):
                    m[v][int(v == 7)] += 1
                for i in (0, 1):
                    m[v][i] = max(m[v][i], m[u][i])
    return tuple(z), tuple(h[1:7] + s[1:7] + sum(m[:8], []))


def search(first):
    groups = defaultdict(dict)
    for h in product(range(3), repeat=6):
        for b in product(range(2), repeat=6):
            z, k = prefix(h, first, b)
            groups[z].setdefault(k, []).append((h, b))
    assert Counter(map(len, groups.values())) == {1: 16216, 2: 82}
    return [list(x.values()) for x in groups.values() if len(x) == 2]


def choose(found):
    for first, groups in zip((40, 19), found, strict=True):
        for j, pair in enumerate(groups):
            # Placements favour few occupied sites. For the door comparison
            # hold all six occupations fixed and change just one first issue.
            for mode in ("door", "unit"):
                fits = []
                for (h, b), (g, c) in product(*pair):
                    if mode == "door":
                        ok = b == c and sum(i != j for i, j in zip(h, g)) == 1
                    else:
                        ok = (
                            h == g
                            and sum(b) == sum(c)
                            and sum(i != j for i, j in zip(b, c)) == 2
                        )
                    if ok:
                        fits.append((sum(b), [0, *h, 0], list(b), [0, *g, 0], list(c)))
                if fits:
                    _, h, b, g, c = min(fits)
                    yield [first, j, mode, [[h, b], [g, c]]]
                else:
                    assert mode == "unit"


def run(A, app, idx, pr, first, h, b, v, q, rev, threshold=None):
    residents = [19, 40] + [u for u, i in zip(U[1:-1], b, strict=True) if i]
    pair = (21, 38) if v == 23 else (10, 3)
    return R["run"](
        A,
        app,
        idx,
        (pr, pair, h, first),
        None,
        0,
        q,
        rev,
        residents=residents,
        threshold=threshold,
    )


def acquire(menu):
    A = run_path(str(HERE / "acquire.py"))["A"]
    for pr in (False, True):
        app, idx = A["R"]["SWAP"](A["R"]["A"]["apparatus"](pr), 40, 19)
        for first, j, mode, opts in menu:
            trials = []
            for h, b in opts:
                rows = []
                for v, q in TESTS:
                    args = (A, app, idx, pr, first, h, b, v, q)
                    row = run(*args, False)
                    assert row == run(*args, True)
                    rows.append(row)
                trials.append(rows)
            yield [pr, first, j, mode, trials]


def encode(menu):
    return json.dumps([menu, list(acquire(menu))], separators=(",", ":")).encode()


def prices(A, a, idx, hand, bits, rev):
    """Measure [units before first issue, paid door] on six independent copies."""
    native = A["N"]
    workers = [int(idx[u]) for u in A["IDS"]]
    hand, bits = tuple(map(int, hand)), tuple(map(int, bits))
    assert len(hand) == 8 and len(bits) == 6 and set(bits) <= {0, 1}
    stock, doors = a.stock.copy(), a.hand.copy()
    stock[workers] = (1, *bits, 1)
    doors[workers] = hand
    opening = native["Settlement"](replace(a, stock=stock, hand=doors))
    opening.advance(reverse=rev)
    assert opening.settled and not opening.credit.any() and not opening.debit.any()
    result = []
    for u in workers[1:-1]:
        # A reservation is space for two payments, not a grant.
        bank = native["reserve"](opening, {u: 2})
        while not bank.debit[u]:
            # Stop after this buyer's visit, before a neighbour can issue back.
            limit = 1 + (u - int(bank.progress[0])) % 2
            A["FUND"](bank, [u], limit=limit, reverse=rev)
        assert bank.debit.sum() == 1 and not bank.credit[u]
        grants = bank.funding_log[u, 0]
        assert grants in ((1,), (1, 1))
        result.append([len(grants), int(bank.words(u)[0])])
    return result


def measure(menu):
    A = run_path(str(HERE / "acquire.py"))["A"]
    for pr in (False, True):
        app, idx = A["R"]["SWAP"](A["R"]["A"]["apparatus"](pr), 40, 19)
        for first, j, mode, opts in menu:
            bills = []
            for h, b in opts:
                args = (A, app, idx, h, b)
                bill = prices(*args, False)
                assert bill == prices(*args, True)
                bills.append(bill)
            yield bills


def history(pr, first, bills, trial, probe, n=93):
    # Recover service positions as a diagnostic. All decisions below are
    # made on local receipt counts and on signed reports in the books.
    log, raw, front, hashes = trial
    book = tuple(map(bytes.fromhex, raw))
    slot = P["slots"](pr)
    M = [[0] * 8 for _ in range(8)]
    funds = [601, *[2 - p for p, _ in bills], 601]
    hand = [0, *[h for _, h in bills], 0]
    pages = [bytearray() for _ in U]
    events = [[] for _ in U]
    received = {19: [], 40: []}
    gift = []
    for t in range(320):
        incoming = defaultdict(list)
        for i in LANES[(first + t) % 2]:
            for _ in range(min(3, max(0, funds[i] - 1))):
                d = hand[i]
                hand[i] = (d + 1) % 3
                dest = DOORS[i][d]
                funds[i] -= 1
                pages[i].append(d)
                events[i].append((t, d, *M[i]))
                if dest != 8:
                    incoming[dest].append((3 + slot[U[dest]].index(U[i]), tuple(M[i])))
        for k, frames in incoming.items():
            u = U[k]
            before = M[k][k]
            for code, packet in sorted(frames):
                pages[k].append(code)
                events[k].append((t, code, *packet))
                M[k] = list(map(max, M[k], packet))
                M[k][k] += 1
                funds[k] += 1
                if u in received:
                    received[u].append(M[k][7 - k])
            if u == probe and before < n <= M[k][k]:
                funds[k] += 1
                gift.append([u, len(pages[k])])
        if t == 47:
            early = (hand.copy(), funds.copy(), [r.copy() for r in M])
        if t == 55:
            assert not gift and early[0] == hand
            for i, (c, d) in enumerate(zip(early[1], funds)):
                assert d - c == (-10 if i in (0, 7) else 0)
                assert all(M[i][j] - early[2][i][j] == 2 for j in (0, 7))
                assert M[i][i] - early[2][i][i] == (
                    2 if i in (0, 7) else 6 if i in (1, 4) else 3
                )
    assert tuple(pages) == book and gift == log
    assert [received[40], received[19]] == front
    return events, R["P"]["addresses"]((book, front, hashes), 40)


def reserve_test(menu, rows, thresholds):
    A = run_path(str(HERE / "acquire.py"))["A"]
    app, idx = A["R"]["SWAP"](A["R"]["A"]["apparatus"](False), 40, 19)
    for (first, j, mode, opts), (pr, f, k, kind, trials) in zip(
        menu, rows[: len(menu)], strict=True
    ):
        assert not pr and (f, k, kind) == (first, j, mode)
        touched = tuple(
            u for u, a, b in zip(U, trials[0][0][1], trials[1][0][1]) if a != b
        )
        v = 23 if touched == (10, 3) else 8
        for n in thresholds:
            release = []
            for h, b in opts:
                args = (A, app, idx, False, first, h, b, v, 16)
                t = run(*args, False, n)
                assert t == run(*args, True, n)
                release.append(t)
            yield [v, n, release]


DIGEST = {
    "fresh": "b8c9a87fd0179fa97ddf46c546e99e2a593dff24df6cb7664e04bc0bf44b2fca",
    "purchases": "ad2d8f1542d4dbaebb2b3f96027167efccda3e527cacb241493c39e35e1c74f9",
    "later": "551a762ae06657e2d953ff8b6c93e06774a8077c510bd3b4ba2237772cec99e4",
    "positions": "1e15890d89b1a98cb6f6dc1a5cf073473fb150069ffecfaba5523b0ce53196d6",
    "registrations": "164e840943b01d85e5e21d0afd944eecf27f8512a9ceaa524a072e424f08d362",
}


def read(name):
    raw = decompress((HERE / f"{name}.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == DIGEST[name]
    return json.loads(raw)


def amount(records, at, field):
    return [sum(row[field] for row in book[at - 1 : at + 1]) for book in records]


def contrast(records, at, field):
    a, b = amount(records, at, field)
    return b - a


def dates(records):
    return [[t for t, m in z] for z in records]


def panel(pr, first, opts, bills, trials, labels):
    for (h, b), p in zip(opts, bills, strict=True):
        assert p == [[2 - x, d] for x, d in zip(b, h[1:-1], strict=True)]
    views = []
    for k, (v, q) in enumerate(TESTS):
        views.append(
            [history(pr, first, p, t[k], v) for p, t in zip(bills, trials, strict=True)]
        )
    (x, X), (y, Y) = views[0]
    assert X == Y  # both expanded sponsor journals, including the stored reports

    def pair(a, b):
        return tuple(u for u, i, j in zip(U, a, b) if i != j)

    def marks(a):
        return [[(r[0], r[1], r[2], r[-1]) for r in site] for site in a]

    touched = pair(trials[0][0][1], trials[1][0][1])
    assert touched in ((10, 3), (21, 38))
    assert pair(marks(x), marks(y)) == touched
    # Following other workers' own counts can expose an earlier difference.
    assert x[1] != y[1] and x[4] != y[4]
    side = int(touched == (21, 38))
    relay, source = (8, 21) if side else (23, 10)
    for events, observed in zip((x, y), labels, strict=True):
        largest = 0
        marked = []
        for t, c, *packet in events[U.index(relay)]:
            if t >= 24:
                break
            if c >= 3:
                largest = max(largest, packet[U.index(source)])
                marked.append(largest)
        assert marked == observed

    def receive(v):
        return [book[side][0] for events, book in v]

    far = receive(views[1 + side])
    near = receive(views[2 - side])
    change = contrast(far, 33, 0)
    assert abs(change) == 1
    k, step = next(
        (i, b - a) for i, (a, b) in enumerate(zip(*labels, strict=True), 1) if a != b
    )
    assert 4 <= k <= 14 and step == -change
    assert dates(near)[0] == dates(near)[1]
    assert contrast(near, 34, 1) == contrast(near, 36, 1) == change
    # For both interventions verify equality of everything outside the pair
    # up to the release, including incoming marks before the maximum.
    for k in (1, 2):
        u = TESTS[k][0]
        a, b = views[k]
        cut = trials[0][k][0]
        assert cut == trials[1][k][0]
        stop = a[0][U.index(u)][cut[0][1] - 1][0]
        for a0, old in ((a[0], x), (b[0], y)):
            for after, before in zip(a0, old, strict=True):
                assert [r for r in after if r[0] <= stop] == [
                    r for r in before if r[0] <= stop
                ]
    return touched, far, near, change


def outside(t, arm):
    log, raw, front, digests = t
    return log, tuple(w for u, w in zip(U, raw) if u not in arm), front, digests


def check():
    menu, rows = read("fresh")
    bills = read("purchases")
    labels = read("registrations")
    assert len(labels) == 380
    assert len(menu) == 190 and len(rows) == 380
    assert Counter((u, m) for u, j, m, opts in menu) == {
        (u, m): n for u in (19, 40) for m, n in (("door", 82), ("unit", 13))
    }
    if "--search" in sys.argv:
        assert menu == list(choose(search(first) for first in (40, 19)))
    if "--native" in sys.argv:
        assert encode(menu) == decompress(OUT.read_bytes())
        assert list(measure(menu)) == bills
        assert list(register(menu, rows)) == labels
        for name, ns in (("later", [141, 144]), ("positions", range(94, 99))):
            assert list(reserve_test(menu, rows, ns)) == read(name)
    originals = {}
    results = Counter()
    extra = {name: iter(read(name)) for name in ("later", "positions")}
    for i, ((pr, first, j, mode, trials), costs) in enumerate(
        zip(rows, bills, strict=True)
    ):
        f, k, m, opts = menu[i % 190]
        assert (pr, first, j, mode) == (i >= 190, f, k, m)
        diff = [sum(x[g] != y[g] for x, y in zip(*costs)) for g in range(2)]
        assert diff == ([0, 1] if mode == "door" else [2, 0])
        arm, far, near, d = panel(pr, first, opts, costs, trials, labels[i])
        results[mode, arm] += 1
        ext = [[outside(t, arm) for t in test] for test in trials]
        if not pr:
            side = int(arm == (21, 38))
            for name, seq in extra.items():
                for n in [141, 144] if name == "later" else range(94, 99):
                    v, num, test = next(seq)
                    assert (v, num) == ((23, 8)[side], n)
                    r = [
                        history(pr, first, p, t, v, n)[1][side][0]
                        for p, t in zip(costs, test, strict=True)
                    ]
                    at = {141: 50, 144: 51}.get(n, 36)
                    same = dates(r)[0] == dates(r)[1]
                    sign = contrast(r, at, 1) * d
                    assert same and sign == 1
                    assert contrast(r, 36 + 2 * ((n - 93) // 6), 1) == d
                    results[n] += 1
                    for e, t in zip(ext, test, strict=True):
                        e.append(outside(t, arm))
        if mode == "door":
            originals[pr, first, j] = ext
        else:
            assert originals[pr, first, j] == ext

    assert all(next(it, None) is None for it in extra.values())
    assert all(results[n] == 190 for n in [141, 144, *range(94, 99)])
    print(
        "Clock and mark predictions, 380 initial pairs and 1,330 later checks.", results
    )


def early(A, app, idx, first, h, b, relay, raw, rev):
    N = A["N"]
    stock, hand = app.stock.copy(), app.hand.copy()
    ids = [int(idx[v]) for v in U]
    stock[ids] = (1, *b, 1)
    hand[ids] = h
    quiet = N["Settlement"](replace(app, stock=stock, hand=hand))
    quiet.advance(reverse=rev)
    assert quiet.settled and not quiet.debit.any() and not quiet.credit.any()
    x, y = int(idx[first]), int(idx[59 - first])
    bank = N["reserve"](quiet, {x: 600, y: 600})
    offset = (first - int(bank.progress[0])) % 2
    A["FUND"](bank, {x: 600}, limit=1 + offset, reverse=rev)
    A["FUND"](bank, {y: 600}, limit=23, reverse=rev)
    assert bank.debit[x] == bank.debit[y] == 36
    assert all(
        bytes.fromhex(w).startswith(bank.words(i).tobytes())
        for i, w in zip(ids, raw, strict=True)
    )
    return [
        e["latestForeignCredit"]
        for e in bank.journal(int(idx[relay]))
        if e["kind"] == "credit"
    ]


def register(menu, rows):
    A = run_path(str(HERE / "acquire.py"))["A"]
    setups = {}
    for row, (pr, first, j, mode, trials) in enumerate(rows):
        opts = menu[row % len(menu)][-1]
        arm = tuple(u for u, a, b in zip(U, trials[0][0][1], trials[1][0][1]) if a != b)
        relay = 8 if arm == (21, 38) else 23
        if (pr, relay) not in setups:
            pair = (8, 21) if relay == 8 else (10, 23)
            setups[pr, relay] = A["R"]["SWAP"](A["R"]["A"]["apparatus"](pr), *pair)
        out = []
        for (h, b), trial in zip(opts, trials, strict=True):
            args = A, *setups[pr, relay], first, h, b, relay, trial[0][1]
            t = early(*args, False)
            assert t == early(*args, True)
            out.append(t)
        yield out


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
