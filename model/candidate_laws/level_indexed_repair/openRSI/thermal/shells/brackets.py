"""Three observers bound a stationary clock comparison. See BRACKETS.md."""

from fractions import Fraction as Q
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
DIGEST = "a5aa8019d7edb9d25ddac34803501b84abb502ab3779e7874b2c2496f8321170"
A, C, B = 1122, 1608, 1229
# At eight earlier signs one table fits both complete orders.
PRICES = [
    {A: (-5, [4, 13, 1, 4, 13]), C: (0, [10, 1, 7, 10, 1]), B: (-3, [1, 16, 1, 1])},
    {
        A: (1, [1, 1, 13, 1, 4, 13, 1, 4]),
        C: (7, [1, 7, 10, 1, 7]),
        B: (0, [4, 1, 1, 16, 1, 1, 16, 1]),
    },
]


def record(rows, path, links, rev):
    result = {}
    for u, start, text in rows:
        words = bytes.fromhex(text)
        assert start >= 8 and all(w >> 3 == 31 for w in words)
        dates = {
            t: 8 + 2 * j for j, t in enumerate(i for i, v in enumerate(path) if v == u)
        }
        assert len(words) == 8 + 2 * len(dates)
        for t, j in dates.items():
            assert 0 < t < len(path) - 1
            assert words[j] % 8 == 3 + sorted(links[u], reverse=rev).index(path[t - 1])
            assert words[j + 1] % 8 == links[u].index(path[t + 1])
        result[u] = (words, dates)
    assert set(result) == {A, C, B}
    return result


def interval(data, u, t, h, m):
    w, dates = data[u]
    assert t < h and dates[t] >= m
    return w[dates[t] - m : dates[h] + 1]


def trial_gaps(x, y, n):
    # A single calibration across copies. Only the B conversion changes.
    prices = [
        {
            A: (0, [n + 3, n + 14, 1, n + 3, n + 14]),
            C: (n + 4, [n + 11, 1, n + 6, n + 11, 1]),
            B: (n + 1, [1, n + 17, 1, n]),
        },
        {
            A: (0, [1, 1, n + 14, 1, n + 3, n + 14, 1, n + 3]),
            C: (8 + Q(28, n), [1, n + 6, n + 11, 1, n + 6]),
            B: (-1, [2, 1, 1, n, 1, 1, n, 1]),
        },
    ]
    table = {}
    out = []
    for copy, (data, assign) in enumerate(zip((x, y), prices, strict=True)):
        order = []
        for u, (offset, prices_u) in assign.items():
            w, events = data[u]
            assert len(events) == len(prices_u) + 1
            factor = 2 + Q(14, n) if copy and u == B else Q(1)
            for k, (t, j) in enumerate(events.items()):
                order.append((t, offset + factor * sum(prices_u[:k])))
                if k < len(prices_u):
                    key = (u, w[j - 4 : j + 3])
                    assert table.setdefault(key, prices_u[k]) == prices_u[k]
        times = [v for t, v in sorted(order)]
        out.extend(b - a for a, b in zip(times, times[1:]))
    return out


def sharp(x, y):
    # n times each date difference is quadratic by construction.
    # Recover that polynomial exactly, check positivity for every n >= 57.
    for a, b, c in zip(*(trial_gaps(x, y, n) for n in (1, 2, 3)), strict=True):
        linear = 2 * b - a
        p = (3 * c - 2 * b - linear) / 2
        q = linear - 3 * p
        r = a - p - q
        assert p >= 0 and q >= 0 and r >= -56 and (p >= 1 or q >= 1)


def trial_pair(x, y):
    # Match the two four-receipt blocks including three earlier signs.
    for u, t, h, i, j in [(A, 11, 211, 47, 183), (B, 8, 208, 50, 186)]:
        assert interval(x, u, t, h, 3) == interval(y, u, i, j, 3)
        assert len(interval(x, u, t, h, 3)) == 10
    assert 8 < 11 < 77 < 204 and 201 < 204 < 208 < 211
    assert 47 < 50 < 118 < 149 and 118 < 181 < 183 < 186
    for data, u, stops in (
        (x, A, [11, 77, 201, 211]),
        (x, B, [8, 204, 206, 208]),
        (y, A, [47, 149, 181, 183]),
        (y, B, [50, 118, 120, 186]),
    ):
        assert [t for t in data[u][1] if stops[0] <= t <= stops[-1]] == stops

    # Second comparison. Match seven earlier signs and the whole enclosed word.
    assert (
        33 < 206 < 208 < 285
        and 201 < 206 < 208 < 211
        and 120 < 133 < 139 < 181 < 183 < 186
    )
    for u, t, h, i, j in [
        (A, 201, 211, 181, 183),
        (C, 33, 285, 133, 139),
        (B, 206, 208, 120, 186),
    ]:
        assert interval(x, u, t, h, 7) == interval(y, u, i, j, 7)
        assert len(interval(x, u, t, h, 7)) == (12 if u == C else 10)
    assert interval(x, B, 206, 208, 8) != interval(y, B, 120, 186, 8)

    sharp(x, y)
    table = {}
    for data, prices in zip((x, y), PRICES, strict=True):
        ordered = []
        for u, (off, gaps) in prices.items():
            w, times = data[u]
            assert len(times) == len(gaps) + 1
            total = 0
            for k, (t, j) in enumerate(times.items()):
                ordered.append((t, off + total, total))
                if k < len(gaps):
                    key = (u, w[j - 8 : j + 3])
                    value = gaps[k]
                    assert value > 0 and table.setdefault(key, value) == value
                    total += value
        ordered.sort()
        # Each local unit may independently vary by one percent on each copy.
        for (_, t, p), (_, s, q) in zip(ordered, ordered[1:]):
            assert t + Q(p, 100) < s - Q(q, 100)
    print("Consistent eight-sign prices", len(table))


def check():
    raw = decompress((HERE / "brackets.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    old = run_path(str(HERE / "receiver_843.py"))
    pulse = decompress((HERE / "receiver_843.json.gz").read_bytes())
    assert sha256(pulse).hexdigest() == old["DIGEST"]
    trials = json.loads(pulse)
    H = old["H"]
    R = H["R"]
    sink, links, hand, _, _ = R["read"]()
    same, books, _ = R["pair_data"]()
    assert links == same
    for rev, (flag, pack) in zip((False, True), json.loads(raw), strict=True):
        assert rev == flag
        records = []
        for (u, paths), (source, rows) in zip(trials, pack, strict=True):
            assert u == source
            records.append(record(rows, paths[-1], links, rev))
        trial_pair(*records)
    graph, coeff = H["graph"](links), H["coeff"]()
    for k, (source, paths) in enumerate(trials):
        assert source == (732, 2124)[k]
        _, _, (n, _, _) = old["replay"](links, hand, sink, books[k], paths)
        assert n == (81, 94)[k]
        psi = H["lift"](links, graph, coeff, books[k])
        d = psi[B] - psi[C]
        assert abs(d - (208.134, -60.857)[k]) < 0.001
        print(source, d, "maximum drift", Q(4 * n, 3))
    assert Q(20813 + 6085, 100) - Q(4 * (81 + 94), 3) > 35


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
