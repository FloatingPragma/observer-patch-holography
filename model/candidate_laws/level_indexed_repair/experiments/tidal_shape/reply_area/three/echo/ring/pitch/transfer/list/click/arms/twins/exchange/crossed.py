"""Same local records, opposite order at 10 or 21. Test two clock interpretations."""

from collections import Counter, deque
from dataclasses import replace
from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
F = run_path(str(HERE / "fresh.py"))
R = run_path(str(HERE / "blind" / "durations.py"))
IDS = F["U"]
OUT = HERE / "crossed.json.gz"
DIGEST = "d9e015f6165ec30bb8b736340ff0333010404aaa76b2837efd3e1d86eab45808"


def prefix(x, y):
    return next(
        (i for i, (a, b) in enumerate(zip(x, y)) if a != b), min(len(x), len(y))
    )


def choices():
    menu, panel = F["read"]("fresh")
    labels = F["read"]("registrations")
    used = set()
    for row, (pr, first, j, mode, trials) in enumerate(panel):
        a, b = trials
        arm = tuple(u for u, x, y in zip(IDS, a[0][1], b[0][1], strict=True) if x != y)
        assert arm in ((10, 3), (21, 38))
        if pr != (arm == (10, 3)):
            continue
        # The pulse acts on the far relay. Keep the booking order that
        # admits the near relay ahead of the other sender.
        sites = (10, 23, 3, 8) if pr else (21, 8, 38, 23)
        assert tuple(F["P"]["slots"](pr)[sites[0]][:2]) == sites[1:3]
        first0, k, kind, opts = menu[row % 190]
        assert (first, j, mode) == (first0, k, kind)
        assert row % 190 not in used
        used.add(row % 190)
        n = prefix(*labels[row])
        assert 3 <= n <= 13
        early = tuple(lst[n] for lst in labels[row])
        assert abs(early[0] - early[1]) == 1
        low = early.index(min(early))
        yield (
            row,
            sites,
            n + 1,
            early,
            low,
            first,
            opts,
            [(t[0], t[1 if pr else 2]) for t in trials],
        )
    assert len(used) == 190


def race(sites, pair):
    target, relay, side, grant = map(IDS.index, sites)
    copies = []
    for pulse, (g, raw, _, _) in enumerate(pair):
        book = tuple(map(bytes.fromhex, raw))
        p = R["D"]["routes"](target == 5, book)
        if pulse:
            cut = p[grant][92][0] + 1
            while cut < len(book[grant]) and book[grant][cut] >= 3:
                cut += 1
            assert g == [[sites[3], cut]]
        else:
            assert not g
        copies.append((book, p))
    (a, p), (b, q) = copies
    h = prefix(a[target], b[target])
    earlier = [c for c in p[target] if c[0] < h]
    assert earlier == [c for c in q[target] if c[0] < h]
    (i, u, x), (j, v, y) = [c for c in p[target] if c[0] >= h][:2]
    (m, z, w), (n, r, s) = [c for c in q[target] if c[0] >= h][:2]
    assert (i, j, m, n) == (h, h + 1, h, h + 2)
    assert u == r == relay and v == z == side and w == y
    assert a[side][: y + 1] == b[side][: y + 1]
    assert s - x in (0, 1) and (s == x) == (a[relay][: x + 1] == b[relay][: x + 1])
    anchors = {}
    for sender in (u, v):
        anchors[IDS[sender]] = tuple(
            (k + 1, t + 1) for t, d, k in earlier if d == sender
        )[-2:]
        assert len(anchors[IDS[sender]]) == 2
    return copies, h, x, y, s - x, anchors


def reacquire(A, settings, first, opts, trial, grant, rev):
    worker, reader = (8, 3) if grant == 8 else (38, 23)
    a, idx = settings
    N = A["N"]
    assert idx[worker] == 0 and idx[reader] == a.bea
    hand, stock = a.hand.copy(), a.stock.copy()
    ids = [int(idx[u]) for u in IDS]
    h, b = opts
    hand[ids] = h
    stock[ids] = (1, *b, 1)
    base = N["Settlement"](replace(a, hand=hand, stock=stock))
    base.advance(reverse=rev)
    assert base.settled and not base.debit.any() and not base.credit.any()
    x, y = int(idx[first]), int(idx[59 - first])
    pulse = bool(trial[0])
    at = int(idx[grant])
    bank = N["reserve"](base, {x: 600, y: 600, **({at: 1} if pulse else {})})
    offset = (first - int(bank.progress[0])) % 2
    A["FUND"](bank, {x: 600}, limit=1 + offset, reverse=rev)
    elapsed = 1
    pay = {y: 600}
    if pulse:
        while bank.credit[at] < 93:
            assert elapsed < 319
            if pay:
                A["FUND"](bank, pay, limit=1, reverse=rev)
                pay = {}
            else:
                bank.advance(limit=1, reverse=rev)
            elapsed += 1
        pay = {at: 1}
        assert trial[0] == [[grant, len(bank.words(at))]]
    A["FUND"](bank, pay, limit=320 - elapsed, reverse=rev)
    assert [bank.words(u).tobytes().hex() for u in ids] == trial[1]
    assert not bank.remaining and not bank.settled
    fronts = []
    for u in (worker, reader):
        fronts.append(
            [
                r["latestForeignCredit"]
                for r in bank.journal(idx[u])
                if r["kind"] == "credit"
            ]
        )
    return fronts


def generate():
    api = run_path(str(HERE / "acquire.py"))["A"]
    settings = {
        p: api["R"]["SWAP"](api["R"]["A"]["apparatus"](p), *pair)
        for p, pair in ((True, (8, 3)), (False, (38, 23)))
    }
    for row, sites, _, _, low, first, opts, t in choices():
        reports = []
        for trial in t[low]:
            args = api, settings[sites[0] == 10], first, opts[low], trial, sites[3]
            front = reacquire(*args, False)
            assert front == reacquire(*args, True)
            reports.append(front)
        yield [row, low, reports]


def dates(copies, limits, slack=()):
    # Variable per issue, successive copies of a matched issue agree.
    A, B = copies
    index = {}
    equiv = {}
    entries = []
    links = []
    for copy, (book, p) in enumerate((A, B)):
        labels = {}
        for u, s in enumerate(book):
            for k, r in enumerate(s):
                if r < 3:
                    node = (int(copy and k >= limits[u]), u, k)
                    labels[u, k] = (index.setdefault(node, len(index)), 0)
        for u, row in enumerate(p):
            for i, v, j in row:
                x, _ = labels[v, j]
                if copy and i < limits[u]:
                    old = entries[0][u, i][0]
                    if x != old:
                        assert equiv.setdefault(x, old) == old
                if (copy, u, i) in slack:
                    z = index.setdefault((copy, u, i), len(index))
                    labels[u, i] = (z, 0)
                    links.append((x, z))
                else:
                    labels[u, i] = (x, 1)
        entries.append(labels)
    n = len(index)
    edges = [[] for _ in range(n)]
    deg = [0] * n
    times = [0] * n
    for idx, e in enumerate(entries):
        for u, s in enumerate((A if idx == 0 else B)[0]):
            for j in range(len(s) - 1):
                p, h = e[u, j]
                q, k = e[u, j + 1]
                p = equiv.get(p, p)
                q = equiv.get(q, q)
                edges[p].append((q, h - k + 1))
                deg[q] += 1
    for x, z in links:
        edges[equiv.get(x, x)].append((z, 2))
        deg[z] += 1
    assert len(links) == len(slack)
    # Every edge gives a lower bound. Propagate on the finite DAG and
    # verify the resulting dates directly on both complete books.
    order = deque(i for i, v in enumerate(deg) if not v)
    while order:
        i = order.popleft()
        for j, w in edges[i]:
            times[j] = max(times[j], times[i] + w)
            deg[j] -= 1
            if deg[j] == 0:
                order.append(j)
    assert not any(deg)
    result = []
    for ix, (book, p) in enumerate((A, B)):
        t = [
            [
                times[equiv.get(v, v)] + h
                for i in range(len(row))
                for v, h in [entries[ix][u, i]]
            ]
            for u, row in enumerate(book)
        ]
        for u, row in enumerate(p):
            assert all(
                (
                    t[u][i] > t[v][j] + 1
                    if (ix, u, i) in slack
                    else t[u][i] == t[v][j] + 1
                )
                for i, v, j in row
            )
            assert all(r < s for r, s in zip(t[u], t[u][1:]))
        result.append(t)
    for u, h in enumerate(limits):
        assert result[0][u][:h] == result[1][u][:h]
    return result


def check():
    raw = decompress(OUT.read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    counts = Counter()
    sample = {}
    for record, sel in zip(json.loads(raw), choices(), strict=True):
        row, sites, n, early, low, first, opts, t = sel
        assert record[:2] == [row, low]
        target, relay, side, grant = map(IDS.index, sites)
        # Predict the signed position of the paying relay's issue.
        assert race(sites, t[1 - low])[4] == 1
        copies, h, x, y, change, anchors = race(sites, t[low])
        assert change == 0
        reports = []
        for (b, p), front in zip(copies, record[2], strict=True):
            known = R["S"]["replay"](p)
            even, odd = sorted((grant, side), key=lambda i: IDS[i] % 2)
            assert front == [
                [k[odd] for k in known[even][1:]],
                [k[even] for k in known[odd][1:]],
            ]
            reports.append(front[int(IDS[side] % 2)])
        at = prefix(*reports)
        marks = tuple(v[at] for v in reports)
        assert marks[0] == marks[1] + 1
        for b, p in copies:
            assert p[side][at][0] + 1 == y and b[side][y] < 3
        # Direct path from the grant cut through the new mark to the
        # second sender's payment. The next entry has zero-based index cut.
        _, source, paid = copies[1][1][side][at]
        assert source == grant and paid >= t[low][1][0][0][1]
        # Fixed transfer time. Equality up to a change in the signed book,
        # incoming grant, or newly registered count. The count enters
        # before the side's payment and can affect that interval.
        limits = [prefix(u, v) for u, v in zip(copies[0][0], copies[1][0], strict=True)]
        limits[grant] = min(limits[grant], t[low][1][0][0][1])
        limits[side] = y - 1
        fixed = dates(copies, limits)
        assert fixed[0][side][y] > fixed[1][side][y]
        # Instead keep all three sets of dates used to compare the two
        # arrival orders fixed. Let only the relay ticket arrive later.
        limits = [0] * 8
        limits[target] = h
        limits[relay] = x + 1
        limits[side] = y + 1
        shifted = dates(copies, limits, ((1, target, h + 2),))
        counts[sites] += 1
        if row == 190:
            sample = dict(
                first=first,
                doors=tuple("".join(map(str, o[0])) for o in opts),
                n=n,
                early=early,
                choice=low,
                marks=marks,
                anchors=anchors,
                entries=(h + 1, x + 1, y + 1),
                side_dates=tuple(v[side][y] for v in fixed),
                delays=tuple(
                    v[target][h + 2 * j] - v[relay][x] for j, v in enumerate(shifted)
                ),
            )
    assert counts == {(10, 23, 3, 8): 95, (21, 8, 38, 23): 95}
    print("Reversals at equal dispatch prefixes", counts)
    print("Example", sample)
    return sample


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    if "--native" in sys.argv or "--record" in sys.argv:
        raw = json.dumps(list(generate()), separators=(",", ":")).encode()
        assert sha256(raw).hexdigest() == DIGEST
        if "--record" in sys.argv:
            with OUT.open("xb") as f:
                f.write(compress(raw, mtime=0))
        assert decompress(OUT.read_bytes()) == raw
    check()
