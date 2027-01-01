"""Predict both periods, two reports and two relay jobs from early comparisons."""

from bisect import bisect_left, bisect_right
from collections import Counter
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
V = run_path(str(HERE / "vary.py"))
U, B, P, C = (V[k] for k in ("U", "B", "P", "C"))
DIGEST = {
    59: "1c60805b6307026fb859027c428a52ac60e5f79aea52be1859255000adc7d225",
    83: "bfa8d29658c9e2ffb585333c331eaf141b4a4835d70d18f21981f722c4a7cec5",
}


def scans(b):
    # Fixed early sample on the local turn clock.
    assert len(b) == 900
    r = b
    lag = min(
        range(1, 17), key=lambda j: sum(x != y for x, y in zip(r[16:], r[16 - j :]))
    )
    d = [t for t in range(lag, len(r)) if r[t] != r[t - lag]]

    def span(s):
        u = sorted({t % s for t in d})
        return s - max(y - x for x, y in zip(u, u[1:] + [u[0] + s]))

    s = min(range((d[-1] - d[0]) // 3, lag * 4 - 1, -1), key=span)
    return lag, d[0], s


def short(bits, center):
    a = bits[center - 4 : center + 4]
    if len(a) != 8 or a[:4] != a[4:] or sum(a) != 4:
        return None
    return int(a[:2] == a[2:4])


def compare(bits, reports, cut=12):
    # Reports are (own turn, own receipt, other receipt), in local order.
    x, y = bits
    h, z = reports
    lag, f, m = scans(x[cut : cut + 900])
    a = f + cut - m // 2

    def marked(t):
        # Match the name on the last receipt, using no difference of clock origins.
        ix = bisect_right(h, t, key=lambda r: r[0]) - 1
        assert ix >= 0
        peer = h[ix][2]
        assert peer > 0 and z[peer - 1][1] == peer
        return z[peer - 1][0]

    b = marked(a)
    n = round((marked(a + 26 * m) - b) / 26)
    comparison = []
    for j in range(0, 27, 2):
        left = short(x, a + j * m)
        right = short(y, b + j * n)
        assert left is not None and right is not None
        comparison.append(int(left != right))
    return (lag, m, n, a, b), tuple(comparison)


def work(w, t):
    # One sponsor payment per turn and one per relay intake.
    block = w[t - 1 : t + 4]
    assert len(block) == 5 and block[0] == block[4] and sum(block[:4]) == 6
    return (
        sum(x + y >= 4 for x, y in zip(block, block[1:])),
        sum(x >= 2 for x in block[:4]),
    )


def echoes(h, z, t):
    # First receipt carrying at least the named credit in each direction.
    at = bisect_left(h, t, key=lambda r: r[0])
    trips = []
    for turn, k, _ in h[at : at + 2]:
        assert t <= turn < t + 4
        peer = bisect_left(z, k, key=lambda r: r[2])
        home = bisect_left(h, z[peer][1], key=lambda r: r[2])
        trips.append(h[home][0] - turn)
    assert len(trips) == 2
    return tuple(sorted(trips))


def reading(data, frames, j):
    bits, reports, jobs = data
    _, m, n, a, b = frames
    t, u = a + j * m, b + j * n
    code = short(bits[0], t) + 2 * short(bits[1], u)
    return code, echoes(*reports, t), work(jobs[0], t), work(jobs[1], u)


def decode(pr, words, front):
    bits = tuple(bytes(C["payer"](words[i], first)) for i, first in ((0, 0), (7, 1)))
    if front is None:
        reports = U["received"](words, pr)
    else:
        reports = []
        for w, v in zip(bits, reversed(front), strict=True):
            turns = [i + 1 for i, b in enumerate(w) if b]
            if len(v) == len(turns) + 1:
                turns.insert(0, 0)
            reports.append(
                [(t, k, r) for k, (t, r) in enumerate(zip(turns, v, strict=True), 1)]
            )
    jobs = tuple(
        [r[2] for r in C["intakes"](words[i], pr, v)] for i, v in ((1, 8), (4, 23))
    )
    return bits, reports, jobs


def load(m):
    V["tune"](m)
    f = "books" if m == 64 else f"shift{m}"
    raw = decompress((HERE / (f + ".json.gz")).read_bytes())
    assert sha256(raw).hexdigest() == (U["SHA"]["books"] if m == 64 else DIGEST[m])
    pulses = B["PULSES"] if m == 64 else V["PULSES"]
    seen = set()
    for row in json.loads(raw):
        pr, plan, log, hexes = row[:4]
        words = tuple(map(bytes.fromhex, hexes))
        assert P["triggers"](words, pr, pulses) == log
        k = C["label"]((2, 6), plan)
        assert (pr, k) not in seen
        seen.add((pr, k))
        yield pr, k, decode(pr, words, row[4] if m != 64 else None)
    assert len(seen) == 160


def path(k, pulses):
    keys = [k]
    for g in pulses:
        keys.append(C["label"](keys[-1], g))
    return keys


def dictionary():
    table = {}
    first = []
    for pr, k, d in load(64):
        if pr:
            continue
        frames, _ = compare(*d[:2])
        assert frames[:3] == (4, 64, 64)
        target = path(k, B["PULSES"][:26])[-1]
        table[target] = reading(d, frames, 26)
        first.append((k, reading(d, frames, 0)))
    assert len(table) == 80
    wrong = {k for k, r in first if r != table[k]}
    assert wrong == {(2, 5), (0, 8), (7, 8)}
    keys = {}
    for start in table:
        labels = path(start, B["PULSES"][:26])
        key = tuple(int(table[x][0] in (1, 2)) for x in labels[::2])
        keys[key] = start
    assert len(keys) == 80 and len({w[:-1] for w in keys}) == 79
    return table, keys


def audit():
    table, keys = dictionary()
    print(
        "40 short, 23 single-intake successes",
        Counter((v[0] // 2, v[3][1]) for v in table.values()),
    )
    print("Different travel pairs", len({v[1] for v in table.values()}))
    # Same period at 19, home echoes and both work readings, different period at 40.
    assert table[6, 0] == (0, (5, 7), (1, 2), (1, 2))
    assert table[7, 1] == (2, (5, 7), (1, 2), (1, 2))
    for m in (59, 83):
        result = Counter()
        for pr, opening, data in load(m):
            bits, reports, _ = data
            frames, w = compare(bits, reports)
            predicted = path(keys[w], V["PULSES"])
            assert predicted[0] == opening
            assert frames[:3] == (4, m, m)
            for cut in (8, 20):
                assert compare(bits, reports, cut) == (frames, w)
            _, p, q, t, u = frames
            # Remove all held records before repeating the inference.
            stops = (t + 26 * p + 14, u + 26 * q + 14)
            truncated = tuple(x[:h] for x, h in zip(bits, stops, strict=True))
            early = tuple(
                [r for r in book if r[0] <= stop]
                for book, stop in zip(reports, stops, strict=True)
            )
            assert compare(truncated, early) == (frames, w)
            assert stops[0] < t + 27 * p - 4 and stops[1] < u + 27 * q - 4
            for j in range(27, 100):
                expected = table[predicted[j]]
                observed = reading(data, frames, j)
                assert expected == observed, (pr, opening, j, expected, observed)
                result["held"] += 1
                if predicted[j] in ((6, 0), (7, 1)):
                    result[predicted[j]] += 1
                # One extra turn per step only after the last early comparison.
                bad = short(bits[1], u + j * q + j - 26)
                if bad is None:
                    result["broken"] += 1
                elif bad != expected[0] // 2:
                    result["wrong"] += 1
                if not pr and opening == (2, 6) and j in (27, 28, 29):
                    print("Example", m, frames, w, j, t + j * p, u + j * q, observed)
        print(m, result, flush=True)
        assert result["held"] == 11680 and result[6, 0] == result[7, 1] == 146
        assert (result["broken"], result["wrong"]) == {
            59: (1328, 2172),
            83: (1122, 1186),
        }[m]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    audit()
