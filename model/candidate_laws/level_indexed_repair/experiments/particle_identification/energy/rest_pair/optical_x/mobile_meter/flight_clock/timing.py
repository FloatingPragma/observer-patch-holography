"""Cross the guide using only the eighteen older payment calibrations."""

from collections import Counter
import gzip
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "read.py"))
W = run_path(str(HERE.parents[4] / "duration/free_turns/weighed_time.py"))
A, add = W["A"], W["add"]
X, T, U, Y, GUIDE, CLOCK, ROSTER = (
    LAB[k] for k in ("X", "T", "U", "Y", "GUIDE", "CLOCK", "ROSTER")
)
windows = run_path(str(HERE / "windows.py"))
ranks = windows["ranks"]
DIGEST = "177d1a75f6a9dde017ff8a8913489cf3e2f693a70825b2bf13d7ccd224683cc1"


def load():
    raw = gzip.decompress((HERE / "trigger.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    return json.loads(raw)


def extend(chart, book, panel, delays):
    labels = ranks(chart, book, panel)
    actual = windows["certify"](chart, book, panel, labels)
    for term, pair in actual.items():
        assert delays.setdefault(term, pair) == pair
    return labels


def calibration():
    data = W["archive"]()
    chart = {int(u): pair for u, pair in data["chart"].items()}
    assert all(chart[u] == [list(LAB["R"]["PEERS"](u)), sorted(LAB["R"]["PEERS"](u), reverse=True)]
               for u in ROSTER)
    cal, unit, _ = W["train"](chart, data["pulses"])
    delays = {}
    for seed in range(194, 212):
        sample = data["pulses"][str(seed)]
        times = extend(chart, sample, list(A["passages"](chart, sample, set(chart))), delays)
        if seed == 194:
            assert times[W["K"], W["N"], 3]-times[W["K"], W["N"], 2] == 2
            assert times[CLOCK[-2], T, 2] == times[Y, T, 2]
    # Both pieces are strictly positive in this receiver's earlier book.
    book = data["pulses"]["194"]
    _, credits, _ = W["R"]["local_clocks"](chart, book)
    assert credits[CLOCK[-2], T][1:3] == [5, 8] and credits[Y, T][1] == 6
    panel = list(A["passages"](chart, book, set(chart)))
    # Credits five and six feed the same outgoing issue. Subtract the
    # two passages ending there. Their difference is the strictly positive h.
    edges = {(a, b): k for a, b, k, _ in panel}
    def gap(number, payee, issue):
        common = (T, payee, issue)
        return {edges[(CLOCK[-2], T, number), common]: 1,
                edges[(Y, T, number), common]: -1}

    h = gap(2, Y, 3)
    last, total = A["trace"](panel, (CLOCK[-2], T, 2), [T, CLOCK[-2], T])
    assert last == (CLOCK[-2], T, 3)
    assert cal.implies(add(total, unit, -1))
    # Recover the same h at credits 27 and 28 through the later two-payer intake.
    assert (credits[CLOCK[-2], T][9], credits[Y, T][9]) == (27, 28)
    assert cal.implies(add(gap(10, U, 10), h, -1))
    for row, expected in ((unit, (36, 36)), (h, (0, 36))):
        assert tuple(sum(delays[k][i]*m for k, m in row.items()) for i in range(2)) == expected
    return chart, cal, unit, h, delays


def prefixes(upstream, chart):
    """Follow the unmarked guide and reference to the first issue into T.

    Neither the switches nor the end of the P and Y records are needed.
    """
    assert not {str(T), str(U), str(LAB["E"])}.intersection(upstream)
    local = LAB["decode"](upstream)
    assert local[X] == bytes([4, 5, 2, 0])
    cuts = {X: 4}
    paths = []
    for first in (GUIDE[1], CLOCK[1]):
        assert local[first][0] == chart[first][0].index(X)
        cuts[first] = 1
        path = [X, first]
        while path[-1] != T:
            p, u = path[-2:]
            k = cuts.get(u, 0)
            assert u in local and k+2 <= len(local[u])
            receive, issue = local[u][k:k+2]
            assert receive == 3+chart[u][1].index(p) and issue < 3
            cuts[u] = k+2
            path.append(chart[u][0][issue])
        paths.append(path)
    assert set(paths[0]) & set(paths[1]) == {X, T}
    return paths, {str(u): local[u][:n].hex() for u, n in cuts.items()}


def infer(upstream, chart, cal, unit, h):
    (guide, clock), books = prefixes(upstream, chart)
    passage = list(A["local_passages"](chart, books, set(chart), launch=True))
    start = (GUIDE[1], X, 1)
    a, left = A["trace"](passage, start, guide)
    b, right = A["trace"](passage, start, clock)
    assert a == (Y, T, 1) and b == (CLOCK[-2], T, 1)
    span = add(left, right, -1)
    # The integer is read from the two recorded routes. The calibration
    # must independently imply every difference, including the launch.
    n = (len(guide)-len(clock))//2
    assert cal.implies(add(add(span, h, -1), unit, -n))
    return n


def check():
    chart, cal, unit, h, delays = calibration()
    raw = load()
    assert set(raw) == {"1", "-1"}
    original = LAB["load"]()
    for sense, rows in raw.items():
        assert set(rows) == set(map(str, range(64)))
        hist = Counter()
        for key, row in rows.items():
            i = int(key)
            upstream = {k: v for k, v in row["plain"].items()
                        if int(k) not in (T, U, LAB["E"])}
            n = infer(upstream, chart, cal, unit, h)
            hist[n] += 1
            for mode in ("plain", "vacant", "tagged"):
                book = row[mode]
                pages = LAB["decode"](book)
                vacant = mode == "vacant"
                expected = LAB["edges"](i, vacant)
                expected.update([(GUIDE[1], X), (CLOCK[1], X)])
                assert LAB["match"](chart, pages) == expected
                opening = original["6/"+sense]["trials"][key]["opening"]
                LAB["funded"](opening, pages, vacant=vacant, marked=mode == "tagged", trigger=True)
                assert pages[X] == (bytes([4, 5, 2]) if vacant else bytes([4, 5, 2, 0]))
                if mode == "tagged":
                    assert {u: w.translate(LAB["STRIP"]) for u, w in pages.items()} == plain
                    assert LAB["read_u"](pages[U], chart[U][1].index(T)) == LAB["predict"](i)
                    continue
                panel = list(A["passages"](chart, book, set(chart), launch=True))
                W["witness"](chart, book, panel)
                dates = extend(chart, book, panel, delays)
                if not vacant:
                    assert dates[Y, T, 1]-dates[CLOCK[-2], T, 1] == 2*n
                if vacant:
                    assert pages[T] == bytes([4, 1])
                else:
                    plain = pages
                    assert chart[T][1][pages[T][0]-3] == (Y if n < 0 else CLOCK[-2])
                    verdict = LAB["read_t"](pages[T], chart[T][1])
                    assert verdict == LAB["predict"](i) and (verdict == 3) == (n == 0)
        assert hist == {-3: 1, -2: 6, -1: 15, 0: 20, 1: 15, 2: 6, 3: 1}
    print("B return calibration: all 64 X arrival orders under each optical sense.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
