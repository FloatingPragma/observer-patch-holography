"""Cross-date the two registered readers when P pays an extra turn."""
from collections import Counter
from fractions import Fraction
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
READER = run_path(str(HERE / "transfer.py"))
PACE = READER["PACE"]
TURN = HERE.parents[2] / "orbit/source/turn"
DIGESTS = {
    "books": "db15d2ee873b08ef87dbe59f1fcd4929b2dc371bce4ee53d2af42920b5eafdfb",
    "balanced": "df49856c201d45d6efd98b282f2d1eac13b16101610dd0b738d1422f51c6838c",
}


def indices(word, code):
    return [i for i, t in enumerate(word, 1) if t == code]


def bursts(word, incoming, p, d):
    """F alone. Between which two P receipts does D arrive?"""
    a, b = (indices(word, 3 + incoming.index(u)) for u in (p, d))
    first = 1 if a[0] < b[0] else 2
    counts = [0]
    for i in range(1, 129):
        k = sum(j < b[i - 1] for j in a)
        if i >= first:
            assert a[k - 1] < b[i - 1] < a[k]
        counts.append(k + first - 1)
    sizes = [r - l for l, r in zip(counts, counts[1:])]
    assert set(sizes) <= {1, 2}
    double = [q for q, size in enumerate(sizes, 1) if size == 2]
    return first, double, counts


def width(first, counts):
    """Minimum spread of affine residuals on the D brackets alone."""
    # The chords from first to 32 and 32 to 117 give the lower bound.
    length = 117 - first
    rise = counts[117] - counts[first]
    residuals = [
        rise * (i - first) - length * (counts[i] - counts[first])
        for i in range(first, 129)
    ]
    assert min(residuals) == residuals[0] == residuals[117 - first] == 0
    assert max(residuals) == residuals[32 - first]
    return Fraction(max(residuals), length)


def source(sites, chart, books, double):
    p, h, d, _, _, f, _ = sites
    visits = indices(books[p], 3 + chart[p][1].index(h))
    arrivals = indices(books[f], 3 + chart[f][1].index(d))
    door = chart[p][0].index(f)
    for i in range(1, 128):
        a, b = visits[i-1:i+1]
        assert books[p][a:b-1].count(door) == 1 + (i + 1 in double)
        a, b = arrivals[i-1:i+1]
        w = books[f]
        assert sum(w[j-1] >= 3 and w[j] < 3 for j in range(a, b-1)) == 1


def predict(sites, chart, books, counts, ordinary):
    p, _, d, s, x, f, y = sites
    # A double group adds one to the H close used from the NEXT group on.
    expected = {q: ordinary[q] + counts[q - 1] - (q - 1) for q in range(29, 129)}
    group = {n: q for q in range(1, 129) for n in range(counts[q - 1] + 1, counts[q] + 1)}
    calls = {}
    for u, v, sender in [(s, x, p), (f, y, d)]:
        out, inc = chart[u]
        pay, take = out.index(v), 3 + inc.index(sender)
        j = k = 0
        for t in books[u]:
            k += t == take
            if k > (128 if u == f else counts[-1]):
                break
            if t == pay:
                j += 1
                q = k if u == f else group[k]
                if q >= 29:
                    calls[v, j] = q, expected[q]
    return expected, calls


def compare(sites, books, sent, receipts, counts, first, expected, calls, chart):
    p, h, d, s, x, f, y = sites
    events = [(u, i) for u, word in books.items() for i in range(1, len(word) + 1)]
    incoming = {v: u for u, v in sent.items()}
    launches = {u: indices(books[u], chart[u][0].index(f)) for u in (p, d)}
    extra = {}
    pins = {}
    for q in range(1, 129):
        pins[p, launches[p][counts[q] - 1]] = q
        pins[d, launches[d][q - 1]] = q
        if counts[q] - counts[q - 1] == 2:
            extra[p, launches[p][counts[q] - 2]] = q - 1
    if extra:
        # A paid reply arrives before the extra P launch.
        assert any(
            sent[p, launches[p][counts[k] - 1]][1] < j and sent[f, j][1] < stop
            for (_, stop), k in extra.items()
            for j in indices(books[f], chart[f][0].index(p))
        )
    for q, mark in expected.items():
        pins[h, receipts[h][mark - 1]] = q - 1
    for (u, j), (q, _) in calls.items():
        pins[u, receipts[u][j - 1]] = q
    sign = 1 if first == 1 else -1
    # Period, flight, extra phase, offsets of D H X Y, strictness.
    for period, flight, phase, offsets, strict in [
        (1, 0, 0, (0, 0, 0, 0), False),
        (1, 0, 1, (0, 0, 1, 1), False),
        (2, 1, 2, (0, 1, 2, 2), False),
        (100, 25, 75, (3 * sign, 26, 65, 60), True),
    ]:
        shift = dict(zip((d, h, x, y), offsets, strict=True))
        dates = {(u, i): q * period + shift.get(u, 0) for (u, i), q in pins.items()}
        dates.update({v: k * period + phase for v, k in extra.items()})
        assert PACE["EQUAL"]["exact"](events, dates, sent, incoming, flight, strict)
    return len(sent)


def witness(sites, sent, receipts, calls):
    """Four strict local gaps despite a common mark."""
    p, _, _, s, x, f, y = sites
    assert calls[y, 91] == calls[x, 48] == (117, 253)
    assert sent[f, 545] == (y, receipts[y][90])
    assert sent[f, 546] == (p, 628)
    assert sent[s, 281] == (p, 629)
    assert sent[s, 283] == (x, receipts[x][47])


def check(timing=True):
    totals = Counter()
    for name, digest in DIGESTS.items():
        data = READER["SOURCE"]["archive"](TURN / (name + ".json.gz"), digest)
        for lab, ref in zip(data, PACE["archive"]("books"), strict=True):
            sites = lab["sites"]
            assert sites == ref["sites"]
            p, h, d, _, x, f, y = sites
            chart = {int(k): v for k, v in lab["chart"].items()}
            scale = PACE["scale"](bytes.fromhex(ref["runs"]["FS112"]["words"][str(h)]))
            ordinary = {q: m for m, q in scale.items()}
            for key, trial in lab["runs"].items():
                books = {int(u): bytes.fromhex(w) for u, w in trial["record"]["words"].items()}
                first, double, counts = bursts(books[f], chart[f][1], p, d)
                expected, calls = predict(sites, chart, books, counts, ordinary)
                active = key.endswith("1")
                assert double == (list(range(33, 128, 12)) if active else [])
                source(sites, chart, books, double)
                spread = width(first, counts)
                assert spread == ({1: Fraction(62, 29), 2: Fraction(48, 23)}[first] if active else 0)
                actual = PACE["scale"](books[h])
                assert len(expected) == 100 and all(actual[m] == q for q, m in expected.items())
                for (u, j), (q, mark) in calls.items():
                    tag = "X" if u == x else "Y"
                    assert trial["marks"][tag][0][j - 1] == mark
                    totals[tag] += 1
                    totals["active"] += active
                    totals["miss"] += ordinary[q] != mark
                selected = name == "books" and p == 1728332 and key == "VS1"
                if timing or selected:
                    sent, receipts = PACE["LINKS"]["match"](chart, books)
                    for u, tag in [(x, "X"), (y, "Y")]:
                        assert len(receipts[u]) == len(trial["marks"][tag][0])
                    if selected:
                        witness(sites, sent, receipts, calls)
                        totals["witness"] += 1
                    if timing:
                        totals["deliveries"] += compare(
                            sites, books, sent, receipts, counts, first, expected, calls, chart
                        )
                totals["runs"] += 1
    if timing:
        assert totals.pop("deliveries") == 1238616
    assert totals == dict(runs=64, X=2480, Y=4896, active=3784, miss=3592, witness=1)
    return totals


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check())
