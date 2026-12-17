"""Offline check of the separate 12-path evidence. Python >=3.10, standard library."""

import cmath
import json
import math
from hashlib import sha256
from itertools import permutations
from pathlib import Path


def verify(ok):
    if not ok:
        raise ValueError("Inconsistent release, calibration, counts or prediction.")


def inner(x, y):
    return sum(a.conjugate() * b for a, b in zip(x, y, strict=True))


def length(x):
    return math.sqrt(inner(x, x).real)


def unit(n, i):
    return [complex(j == i) for j in range(n)]


def reader(rows, name):
    peers, raw = rows[str(name)]
    data = bytes.fromhex(raw)
    verify(len(data) == 14 and len(set(peers)) == 3 and name not in peers)
    return dict(
        zip(
            peers,
            [int.from_bytes(data[j : j + 2], "little") for j in (8, 10, 12)],
            strict=True,
        )
    )


def passage(c, rows):
    keys = c["keys"]
    n = len(keys)
    h = keys.index(c["tag"])
    walls = c["ext"]["keys"]
    q = c["tag_charge"] - c["bg"]
    verify(n in (3, 5) and abs(q) in (1, 3, 4))
    verify(c["L"] == [1] * n and c["ext"]["L"] == [2] * len(walls))
    verify(c["q"] == [c["bg"] + q * (i == h) for i in range(n)])
    verify(c["bg"] in (-3, 0) and c["ext"]["q"] == [-3] * len(walls))
    verify(len(set(keys + walls)) == n + len(walls))
    for group in c, c["ext"]:
        for i, name in enumerate(group["keys"]):
            raw = bytes.fromhex(rows[str(name)][1])
            field = group["links"][i]
            verify(raw[1] == group["L"][i] and field[6] == group["q"][i])
            verify(field[:3] == group["E"][i])
            verify(sum(e for e in field[:3] if e != -128) == field[6] - field[5])
            verify(list(reader(rows, name).values()) == group["slots"][i])
    contacts = []
    exits = set()
    for i, x in enumerate(keys):
        for k, (peer, r) in enumerate(reader(rows, x).items()):
            verify(r == c["slots"][i][k])
            if not r:
                continue
            verify(reader(rows, peer)[x] == r)
            j = rows[str(peer)][0].index(x)
            dest = c if peer in keys else c["ext"]
            verify(dest["E"][dest["keys"].index(peer)][j] == -c["E"][i][k])
            if peer not in keys:
                verify(peer in walls)
                exits.add(peer)
                continue
            verify(c["E"][i][k] == 0)
            if x < peer:
                contacts.append((r, i, keys.index(peer)))
    verify(len(contacts) == n - 1)
    verify(exits == set(walls))
    degree = [sum(x in (i, j) for _, i, j in contacts) for x in range(n)]
    verify(sorted(degree) == [1, 1] + [2] * (n - 2))
    at = [0] * n
    groups = []
    depths = {h: 0}
    for r, i, j in sorted(contacts):
        rank = max(at[i], at[j])
        if rank == len(groups):
            groups.append([])
        groups[rank].append((i, j))
        at[i] = at[j] = rank + 1
    for _ in keys:
        for _, i, j in contacts:
            if i in depths:
                depths.setdefault(j, depths[i] + 1)
            if j in depths:
                depths.setdefault(i, depths[j] + 1)
    verify(len(depths) == n)
    cost = [depths[i] * q * q / 108 for i in range(n)]

    def act(v):
        g = math.pi / 4
        for group in groups:
            nxt = [amp * cmath.exp(-1j * cost[i]) for i, amp in enumerate(v)]
            for i, j in group:
                d = (cost[i] - cost[j]) / 2
                k = math.hypot(g, d)
                a = cmath.exp(-1j * (g + (cost[i] + cost[j]) / 2))
                b = 1j * math.sin(k) / k
                nxt[i] = a * (math.cos(k) * v[i] - b * (d * v[i] - g * v[j]))
                nxt[j] = a * (math.cos(k) * v[j] + b * (d * v[j] + g * v[i]))
            v = nxt
        return v

    return act


def modes(act, n, h):
    """Traces give the characteristic polynomial. Solve and check its projectors."""
    cols = [unit(n, i) for i in range(n)]
    traces = []
    polynomial = [1]
    for k in range(1, n + 1):
        cols = [act(c) for c in cols]
        traces.append(sum(v[i] for i, v in enumerate(cols)))
        polynomial.append(
            -sum(a * b for a, b in zip(polynomial, reversed(traces), strict=True)) / k
        )

    def poly(z):
        y = 0
        for coeff in polynomial:
            y = y * z + coeff
        return y

    roots = [1.25 * cmath.exp(2j * math.pi * (j + 0.21) / n) for j in range(n)]
    for _ in range(100):
        changes = [
            poly(z) / math.prod(z - t for l, t in enumerate(roots) if l != k)
            for k, z in enumerate(roots)
        ]
        roots = [z - d for z, d in zip(roots, changes, strict=True)]
        if max(map(abs, changes)) < 1e-13:
            break
    verify(all(abs(abs(z) - 1) < 1e-12 for z in roots))
    roots = [z / abs(z) for z in roots]
    out = []
    for k, z in enumerate(roots):
        v = unit(n, h)
        for l, t in enumerate(roots):
            if l != k:
                v = [(a - t * b) / (z - t) for a, b in zip(act(v), v, strict=True)]
        norm = length(v)
        v = [b / norm for b in v]
        verify(max(abs(a - z * b) for a, b in zip(act(v), v, strict=True)) < 1e-11)
        out.append((norm, z, v))
    out.sort(key=lambda a: -a[0])
    verify(max(abs(inner(x[2], y[2])) for x, y in permutations(out, 2)) < 1e-11)
    return out


def dual(columns):
    """Twice-orthogonalized columns carry a left inverse for the local frequencies."""
    base, transform = [], []
    for i, col in enumerate(columns):
        c = unit(len(columns), i)
        for _ in range(2):
            for b, t in zip(base, transform, strict=True):
                a = inner(b, col)
                col = [x - a * y for x, y in zip(col, b, strict=True)]
                c = [x - a * y for x, y in zip(c, t, strict=True)]
        norm = length(col)
        verify(norm > 1e-10)
        base.append([x / norm for x in col])
        transform.append([x / norm for x in c])
    return [
        [
            sum(t[i] * b[k].conjugate() for t, b in zip(transform, base, strict=True))
            for k in range(len(columns[0]))
        ]
        for i in range(len(columns))
    ]


N = 2**24
M = 33 * (4 * 2 + 8 * 3) + 5 * (4 * 4 + 8 * 5)
EPS = math.sqrt(math.log(2 * M / 1e-6) / (2 * N))


def rates(counts, n):
    verify(len(counts) == n and all(type(c) is int and 0 <= c <= N for c in counts))
    return [c / N for c in counts]


def calibrate(spec, x):
    """Only the priority list, opening and reader identify the filter."""
    n = len(spec)
    stops, b = (8, 0) if n == 3 else (25, 2)
    pairs = list(permutations(range(n), 2))
    freqs = [1] + [spec[i][1] * spec[j][1].conjugate() for i, j in pairs]
    inverse = dual([[f**t for t in range(stops)] for f in freqs])
    V = [[p * abs(v[x]) / v[x] for p in v] for _, _, v in spec]
    A = {
        i: [c / (abs(V[i][x]) * abs(V[b][x])) for c in inverse[1 + pairs.index((i, b))]]
        for i in range(n)
        if i != b
    }
    err = EPS * math.sqrt(sum(length(row) ** 2 for row in A.values())) + 1e-8
    w = spec[b][0]

    def decode(counts):
        data = rates(counts, stops)
        q = unit(n, b)
        for i, row in A.items():
            q[i] = sum(a * p for a, p in zip(row, data, strict=True)) / w
        q[b] = w
        strength = 2 * w * length(q[:b] + q[b + 1 :])
        norm = length(q)
        verify(norm > 0)
        pred = [
            [
                abs(sum(V[i][y] * spec[i][1] ** t * q[i] for i in range(n)) / norm) ** 2
                for y in range(n)
            ]
            for t in range(stops, stops + 8)
        ]
        return strength, pred

    return decode, 2 * err, err / w + EPS + 1e-8


def replay(sites, data):
    verify(data["copies_per_setting"] == N and data["comparisons"] == M)
    verify(len(data["paths"]) == 12)
    readers = set()
    comparisons = calls = away = 0
    high = 0
    for c, p in zip(sites["cases"], data["paths"], strict=True):
        n = len(c["keys"])
        verify(c["keys"] == p["keys"] and c["tag"] == p["tag"])
        spec = modes(passage(c, sites["material"]), n, c["keys"].index(c["tag"]))
        for x, (r, bank) in enumerate(zip(p["keys"], p["banks"], strict=True)):
            verify(r == bank["reader"] and r not in readers)
            readers.add(r)
            decode, error, limit = calibrate(spec, x)
            free, pred = decode(bank["early"])
            copy, _ = decode(bank["copied"])
            verify(
                free - error > 0.807 and copy + error < 0.505 and copy - error < 0.501
            )
            for k, v in zip(
                ("free_score", "copy_score", "score_error", "held_error"),
                (free, copy, error, limit),
                strict=True,
            ):
                verify(abs(bank[k] - v) < 1e-8)
            verify(limit < 0.008)
            for row, raw, printed in zip(
                pred, bank["held"], bank["predicted_billionths"], strict=True
            ):
                actual = rates(raw, n)
                for j, (a, b, y) in enumerate(zip(row, actual, printed, strict=True)):
                    verify(abs(a - y / 1e9) < 1e-8 and abs(a - b) <= limit)
                    if j != x:
                        comparisons += 1
                        high = max(high, abs(a - b))
                best, second = sorted(range(n), key=row.__getitem__, reverse=True)[:2]
                if row[best] - row[second] > 2 * (limit + 1e-9):
                    verify(actual[best] > max(actual[:best] + actual[best + 1 :]))
                    calls += 1
                    away += int(best != x)
    verify(
        (len(readers), comparisons, calls, away) == (38, 688, 296, 207)
        and high < 0.0007
    )
    return {
        "readers": len(readers),
        "remote_rates": comparisons,
        "max_remote_error": round(high, 8),
        "resolved": calls,
        "away": away,
        "abstained": 8 * len(readers) - calls,
    }


def load(root):
    sites = (root / "field_sites.json").read_bytes()
    data = json.loads((root / "local_memory.json").read_bytes())
    verify(sha256(sites).hexdigest() == data["registration"])
    sites = json.loads(sites)
    verify(
        sites["manifest"]
        == data["manifest"]
        == sha256((root / "manifest.json").read_bytes()).hexdigest()
    )
    return sites, data


if __name__ == "__main__":
    print(json.dumps(replay(*load(Path(__file__).resolve().parent / "data")), indent=2))
