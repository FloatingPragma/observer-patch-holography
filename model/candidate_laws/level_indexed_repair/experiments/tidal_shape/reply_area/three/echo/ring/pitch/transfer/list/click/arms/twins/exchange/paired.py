"""Measured return gaps at the two registered sponsors through the same local credit."""

from collections import Counter
from dataclasses import replace
from gzip import compress, decompress
from hashlib import sha256
from pathlib import Path
from runpy import run_path
import json
import sys

HERE = Path(__file__).resolve().parent
BASE = HERE
D = run_path(str(BASE / "panel.py"))
IDS, C = D["IDS"], D["C"]
OUT = HERE / "paired.json.gz"
N = (1, 4, 16, 24, 30, 36)


def due(pair, n, choice):
    _, relay, _, other, _, _ = D["outside"](pair)
    x, y = pair
    m = 3 * n
    if choice == 0:
        return {x: (m, 2), y: (m, 1), other: (m, 1)}
    return {x: (m, 1), relay: (2 * m, 2), other: (m, 1)}


def digest(rows):
    return sha256(
        json.dumps(rows, sort_keys=True, separators=(",", ":")).encode()
    ).hexdigest()


def run(A, a, idx, key, src, n, choice, rev):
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
    todo = {int(idx[u]): item for u, item in due(pair, n, choice).items()}
    budget = {x: count, y: count, **{i: g for i, (_, g) in todo.items()}}
    r = native["reserve"](b, budget)
    offset = (first - int(r.progress[0])) % 2
    A["FUND"](r, {x: count}, limit=1 + offset, reverse=rev)
    assert r.debit[x] == 3 and not r.debit[y] and not r.credit[y]
    pay = {y: count}
    at = 1
    end = 2 * C["T"]["TURNS"]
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
    for u, (threshold, g) in due(pair, n, choice).items():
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

        def local(k):
            return digest(
                pages[
                    : next(
                        i
                        for i, e in enumerate(pages)
                        if e["kind"] == "credit" and e["clock"]["credit"] == k
                    )
                    + 1
                ]
            )

        assert not pages[0]["labels"]
        assert all("peerFirstGateway" not in e for e in pages)
        assert [
            e["grantsSincePrevious"] for e in pages if "grantsSincePrevious" in e
        ] == [[count]]
        assert [
            e["latestForeignCredit"] for e in pages if e["kind"] == "credit"
        ] == reports[index]
        stops.append([local(k) for k in range(2 * n + 1, 2 * n + 6)])
    return [receipts, books, reports, stops]


def acquire():
    A = run_path(str(BASE / "acquire.py"))["A"]
    setups = {
        pr: A["R"]["SWAP"](A["R"]["A"]["apparatus"](pr), 40, 19) for pr in (False, True)
    }
    for key in D["singles"]():
        a, idx = setups[key[0]]
        assert idx[40] == 0 and idx[19] == a.bea
        for n in N:
            for src in key[1]:
                for choice in range(2):
                    args = (A, a, idx, key, src, n, choice)
                    row = run(*args, False)
                    assert row == run(*args, True)
                    yield [*key, n, src, choice, *row]


def native(record):
    rows = list(acquire())
    data = json.dumps(rows, separators=(",", ":")).encode()
    print(len(rows), sha256(data).hexdigest(), flush=True)
    if record:
        with OUT.open("xb") as f:
            f.write(compress(data, mtime=0))
    assert decompress(OUT.read_bytes()) == data


SHA = "b26ae812aacc35a1eb93c0b457506918650c7d20fdc0cd6fb711179810413a64"


def addresses(record, home):
    # front[0] is the report to 40, front[1] the report to 19.
    home_i = IDS.index(home)
    b, f, hashes = record
    i = 1 if home_i == 0 else 0
    return tuple(
        (
            tuple(
                ((pos - j) // 3, f[k][j])
                for j, pos in enumerate(t for t, x in enumerate(b[index]) if x >= 3)
            ),
            hashes[k],
        )
        for index, k in [(home_i, i), (7 - home_i, 1 - i)]
    )


def collect():
    data = decompress(OUT.read_bytes())
    assert sha256(data).hexdigest() == SHA
    panels = {}
    for pr, pair, h, first, n, src, ch, log, raw, front, hashes in json.loads(data):
        pair = tuple(pair)
        key = pr, pair, tuple(h), first
        b = tuple(map(bytes.fromhex, raw))
        assert C["reports"](pr, b) == front
        assert [b[i].count(2) for i in (0, 7)] == [160, 160]
        observed = {}
        for u, cut, g in log:
            word = b[IDS.index(u)]
            assert word[cut - 1] >= 3
            m = [i + 1 for i, x in enumerate(word) if x >= 3][
                due(pair, n, ch)[u][0] - 1
            ]
            while m < len(word) and word[m] >= 3:
                m += 1
            assert m == cut
            observed[u] = (due(pair, n, ch)[u][0], g)
        assert observed == due(pair, n, ch)
        panel = panels.setdefault((key, n), {})
        assert (ch, pair.index(src)) not in panel
        panel[ch, pair.index(src)] = addresses(
            (b, front, hashes), D["outside"](pair)[0]
        )
    assert set(panels) == {(k, n) for k in D["singles"]() for n in N}
    return panels


def gap(a, k):
    return a[k - 1][0] - a[k - 2][0]


def rhythm(a, start):
    turns = {t for t, _ in a}
    word = tuple(int(t in turns) for t in range(start, start + 8))
    assert word[:4] == word[4:] and sum(word) == 4
    return 2 if word[:2] == word[2:4] else 4


def inspect(key, n, data):
    z = 2 * n
    assert set(data) == {(0, 0), (0, 1), (1, 0), (1, 1)}
    books = [data[x] for x in sorted(data)]
    home, far = [[p[d][0] for p in books] for d in (0, 1)]
    # The four rows are A-first, A-second, B-first, B-second.
    hashes = [[p[d][1] for p in books] for d in (0, 1)]
    p = z + 2 + int(home[0][z - 1][1] == z - 2)
    # Check prefix identity using hashes of the native expanded journals too.
    for d, hs in enumerate(hashes):
        for k in range(z + 1, z + 6):
            for i, j in ((0, 1), (2, 3), (0, 3), (2, 1), (0, 2), (1, 3)):
                assert (hs[i][k - z - 1] == hs[j][k - z - 1]) == (
                    books[i][d][0][:k] == books[j][d][0][:k]
                )
    # Check later local turn sequences, with no model of travel time.
    assert [rhythm(a, 152) for a in home] == [2] * 4
    assert [rhythm(a, 152) for a in far] == [4, 4, 2, 4]
    assert all([t for t, _ in home[j]] == [t for t, _ in home[j + 1]] for j in (0, 2))
    if n == 1:
        assert sorted(a[:5] for a in far[::2]) != sorted(a[:5] for a in far[1::2])
        if key[2] == (0, 0, 0, 2, 0, 1, 0, 1):
            assert [a[4] for a in far] == [(9, 3), (10, 3), (10, 4), (9, 4)]
            assert all(a[:4] == far[0][:4] for a in far)
        return 0, 0
    # Both can find the common stopping credit without a message.
    assert home[0][z - 1][1] in (z - 2, z - 3)
    assert home[0][:z] == home[1][:z] == home[2][:z] == home[3][:z]
    assert far[0][: p - 1] == far[1][: p - 1] == far[2][: p - 1] == far[3][: p - 1]
    assert all(p == z + 2 + int(gap(a, z + 1) == 3) for a in far)
    assert gap(far[0], z + 1) in (1, 3)
    assert [gap(a, z + 1) for a in home] == [2, 2, 1, 1]
    assert [gap(a, p) for a in far] == [1, 2, 2, 1]
    assert home[0][:p] == home[1][:p] and home[2][:p] == home[3][:p]
    assert far[0][:p] == far[3][:p] and far[1][:p] == far[2][:p]
    # Either sponsor can learn more after the stop.
    assert sorted(a[: p + 1] for a in far[::2]) != sorted(a[: p + 1] for a in far[1::2])
    assert {a[: p + 1] for a in far[::2]} & {a[: p + 1] for a in far[1::2]}
    assert not {a[: p + 2] for a in far[::2]} & {a[: p + 2] for a in far[1::2]}
    q = p + 1 + int(p == z + 2 and home[0][z - 1][0] == 2 * z)
    assert [a[q - 1][1] - a[z - 1][1] for a in home] == [5, 4, 2, 4]
    assert home[0][: q - 1] == home[1][: q - 1] and home[2][: q - 1] == home[3][: q - 1]
    if key[2] == (0, 0, 0, 2, 0, 1, 0, 1):
        assert [a[p - 1] for a in home] == [
            (4 * n + 5, z),
            (4 * n + 5, z),
            (4 * n + 4, z),
            (4 * n + 4, z),
        ]
        assert [a[p - 1] for a in far] == [
            (4 * n + 5, z + 1),
            (4 * n + 6, z + 1),
            (4 * n + 6, z + 1),
            (4 * n + 5, z + 1),
        ]
    return p - z, q - p


def check():
    cases = collect()
    result = Counter(inspect(key, n, data) for (key, n), data in cases.items())
    assert result == {(3, 1): 40, (2, 1): 40, (2, 2): 20, (0, 0): 20}
    print(
        "Matched comparisons (stopping offset, later home offset), controls (0,0)",
        result,
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    if "--record" in sys.argv or "--native" in sys.argv:
        native("--record" in sys.argv)
    check()
