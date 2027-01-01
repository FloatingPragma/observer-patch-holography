"""A fixed grant protocol whose relay reads its own first issue."""

from dataclasses import replace
from gzip import compress, decompress
from hashlib import sha256
from pathlib import Path
from runpy import run_path
import json
import sys

HERE = Path(__file__).resolve().parent
BASE = HERE
P = run_path(str(BASE / "paired.py"))
D, IDS, C = (P[k] for k in ("D", "IDS", "C"))
OUT = HERE / "own.json.gz"
M = (11, 23, 47, 59, 83)
RULES = ("local", "early", "late")
OPEN = (
    ((21, 38), "00020101", 40),
    ((21, 38), "02020121", 19),
    ((10, 3), "00000121", 19),
    ((10, 3), "00022121", 40),
)


def cases():
    allowed = set(D["singles"]())
    for pr in (False, True):
        for pair, h, first in OPEN:
            key = pr, pair, tuple(map(int, h)), first
            assert key in allowed
            yield key


def terms(pair, m, door, rule):
    assert door in (0, 2)
    _, relay, _, _, side, _ = D["outside"](pair)
    late = door == 2 if rule == "local" else rule == "late"
    return {pair[0]: (m, 3), side: (m, 4), relay: (2 * m - 5 + 4 * late, 2)}


def stop(m):
    assert (m - 11) % 3 == 0
    return 10 + 2 * ((m - 11) // 3)


def run(A, a, idx, key, src, m, rule, rev):
    _, pair, hand, first = key
    h = a.hand.copy()
    s = a.stock.copy()
    for i, v in enumerate(IDS):
        h[idx[v]] = hand[i]
        s[idx[v]] = int(v not in pair)
    native = A["N"]
    b = native["reserve"](native["Settlement"](replace(a, stock=s, hand=h)), [idx[src]])
    A["FUND"](b, [idx[src]], reverse=rev)
    assert b.settled and not b.credit.any() and not b.debit.any()
    x, y = map(int, (idx[first], idx[59 - first]))
    count = C["T"]["BUDGET"]
    # The memory reservation is independent of the first issue.
    common = {int(idx[u]): g for u, (_, g) in terms(pair, m, 0, "early").items()}
    r = native["reserve"](b, {x: count, y: count, **common})
    offset = (first - int(r.progress[0])) % 2
    A["FUND"](r, {x: count}, limit=1 + offset, reverse=rev)
    assert r.debit[x] == 3 and not r.debit[y] and not r.credit[y]
    A["FUND"](r, {y: count}, limit=1, reverse=rev)
    at = 2
    end = 2 * C["T"]["TURNS"]
    relay = int(idx[D["outside"](pair)[1]])
    while not r.debit[relay]:
        assert at < end
        r.advance(limit=1, reverse=rev)
        at += 1
    door = next(t for t in r.words(relay).tolist() if t < 3)
    todo = {int(idx[u]): item for u, item in terms(pair, m, door, rule).items()}
    assert {u: g for u, (_, g) in todo.items()} == common
    assert all(r.credit[i] < k for i, (k, _) in todo.items())
    pay = {}
    while todo:
        assert at < end - 1
        if pay:
            A["FUND"](r, pay, limit=1, reverse=rev)
        else:
            r.advance(limit=1, reverse=rev)
        at += 1
        pay = {}
        for i, (threshold, g) in list(todo.items()):
            if r.credit[i] >= threshold:
                pay[i] = g
                del todo[i]
    A["FUND"](r, pay, limit=end - at, reverse=rev)
    assert not r.remaining and not r.settled and r.debit[x] == r.debit[y] == 480
    receipts = []
    for u, (threshold, g) in terms(pair, m, door, rule).items():
        i = int(idx[u])
        loc = [
            cut
            for (worker, cut), gifts in r.funding_log.items()
            if worker == i and cut > 0 and gifts == (g,)
        ]
        assert len(loc) == 1
        receipts.append([u, loc[0], g])
    books = [r.words(idx[v]).tobytes().hex() for v in IDS]
    reports = [
        r.front[j, : int(r.credit[idx[v]])].tolist() for j, v in enumerate((40, 19))
    ]
    stops = []
    for index, v in enumerate((40, 19)):
        pages = list(r.journal(int(idx[v])))
        assert not pages[0]["labels"]
        assert [
            e["grantsSincePrevious"] for e in pages if "grantsSincePrevious" in e
        ] == [[count]]
        cuts = [j + 1 for j, e in enumerate(pages) if e["kind"] == "credit"]
        assert [pages[t - 1]["latestForeignCredit"] for t in cuts] == reports[index]
        k = stop(m)
        stops.append([P["digest"](pages[:j]) for j in cuts[k - 2 : k + 3]])
    return [receipts, books, reports, stops]


def acquire():
    A = run_path(str(BASE / "acquire.py"))["A"]
    setups = {
        pr: A["R"]["SWAP"](A["R"]["A"]["apparatus"](pr), 40, 19) for pr in (False, True)
    }
    for key in cases():
        a, idx = setups[key[0]]
        assert idx[40] == 0 and idx[19] == a.bea
        for m in M:
            for src in key[1]:
                for rule in RULES:
                    args = (A, a, idx, key, src, m, rule)
                    row = run(*args, False)
                    assert row == run(*args, True)
                    yield [*key, m, src, rule, *row]


def native(record):
    rows = list(acquire())
    data = json.dumps(rows, separators=(",", ":")).encode()
    print(len(rows), sha256(data).hexdigest(), flush=True)
    if record:
        with OUT.open("xb") as f:
            f.write(compress(data, mtime=0))
    assert decompress(OUT.read_bytes()) == data


SHA = "ade75b28e6c09ca005fbfb4f8543ea5351cd43218df8edd610018740b8d9b48e"


def collect():
    data = decompress(OUT.read_bytes())
    assert sha256(data).hexdigest() == SHA
    allowed = set(cases())
    tables = {}
    for pr, pair, h, first, m, src, rule, log, raw, front, hashes in json.loads(data):
        pair = tuple(pair)
        assert (pr, pair, tuple(h), first) in allowed and m in M and rule in RULES
        b = tuple(map(bytes.fromhex, raw))
        home, relay, *_ = D["outside"](pair)
        w = b[IDS.index(relay)]
        door = next(t for t in w if t < 3)
        assert door in (0, 2)
        expected = terms(pair, m, door, rule)
        assert sorted((u, g) for u, k, g in log) == sorted(
            (u, g) for u, (_, g) in expected.items()
        )
        for u, cut, g in log:
            word = b[IDS.index(u)]
            threshold = expected[u][0]
            # The cut ends the first group of receipts reaching the threshold.
            t = [j + 1 for j, c in enumerate(word) if c >= 3][threshold - 1]
            while t < len(word) and word[t] >= 3:
                t += 1
            assert t == cut
            if u == relay:
                assert w.index(door) < cut
        assert C["reports"](pr, b) == front
        assert all(b[i].count(2) == 160 for i in (0, 7))
        panel = tables.setdefault((pr, pair, m, rule), {})
        index = door // 2, pair.index(src)
        assert index not in panel
        panel[index] = P["addresses"]((b, front, hashes), home)
    assert len(tables) == 60
    return tables


def inspect(panel, m, rule):
    # Door 0 with either single, followed by door 2 with either single.
    assert set(panel) == {(0, 0), (0, 1), (1, 0), (1, 1)}
    books = [panel[x] for x in sorted(panel)]
    home, far = [[q[j][0] for q in books] for j in (0, 1)]
    k = stop(m)
    # Compare all prefix matches to hashes of the expanded native journals.
    for j in (0, 1):
        for r in range(k - 1, k + 4):
            for i in range(4):
                for h in range(i):
                    a, b = books[i][j], books[h][j]
                    assert (a[1][r - k + 1] == b[1][r - k + 1]) == (
                        a[0][:r] == b[0][:r]
                    )

    def matched(group, r):
        return sorted(a[:r] for a in group[::2]) == sorted(a[:r] for a in group[1::2])

    margins = matched(home, k), matched(far, k)
    turns = [
        (a[k - 1][0] - 2 * k, b[k - 1][0] - 2 * k)
        for a, b in zip(home, far, strict=True)
    ]
    marks = [a[k][1] - k for a in home]
    assert [P["rhythm"](a, 152) for a in home] == [4, 2, 4, 2]
    assert [P["rhythm"](a, 152) for a in far] == [2] * 4
    if rule == "early":
        assert margins == (False, False)
        assert turns == [(-3, -1), (-3, 0), (-2, -1), (-2, -1)]
        assert marks == [-4, -2, -2, -2]
        return
    if rule == "late":
        assert margins == (True, False)
        assert turns == [(-2, 0), (-2, 0), (-2, 0), (-2, -1)]
        assert marks == [-2, -2, -4, -2]
        return
    assert rule == "local" and margins == (True, True)
    assert turns == [(-3, -1), (-3, 0), (-2, 0), (-2, -1)]
    assert [a[k - 1][1] for a in home] == [k - 4] * 4
    assert marks == [-4, -2, -4, -2]
    for i, j in ((0, 1), (2, 3)):
        assert home[i][:k] == home[j][:k] and home[i][k] != home[j][k]
    assert all(a[: k - 1] == far[0][: k - 1] for a in far)
    assert far[0][: k + 1] == far[3][: k + 1] and far[0][k + 1] != far[3][k + 1]
    assert far[1][: k + 2] == far[2][: k + 2] and far[1][k + 2] != far[2][k + 2]
    assert matched(far, k + 1) and not matched(far, k + 2)
    # Duplicating door 0 for both singles preserves the home law but breaks the far one.
    for j, group in enumerate((home, far)):

        def hist(indexes):
            return sorted(group[i][:k] for i in indexes)

        assert (hist((0, 0, 2)) == hist((1, 1, 3))) == (j == 0)


def check():
    data = collect()
    for (_, _, m, rule), panel in data.items():
        inspect(panel, m, rule)
    print("20 local comparisons, 40 constant-threshold controls, 240 releases")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    if "--record" in sys.argv or "--native" in sys.argv:
        native("--record" in sys.argv)
    check()
