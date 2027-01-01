"""Audit first-dispatch predictions by contacts and separate preparation counts."""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import cos, pi, sqrt

from .experiments.clock_enclosures.phase import observe


def ticket(entry):
    source, door, ordinal = entry["contact"]
    return tuple(source), door, ordinal, entry["packetLabels"]


def test_forecast_and_matching():
    for panel in ("dispatch", "four"):
        rows = observe.records(panel)
        axes = [(False, True), (False, True), (0, 1), (535, 539)]
        if panel == "four":
            axes.append((527, 539))
        for row, settings in zip(rows, product(*axes), strict=True):
            assert tuple(row["opening"]) == settings
            books = row["entries"]
            readers = {"535", "539", "541"}
            if panel == "four":
                readers.add("527")
            addresses = row["addresses"]
            assert all(pair == [str(int(u)//2), int(u) % 2] for u, pair in addresses.items())
            targets = [addresses[u] for u in readers]
            sent, received = Counter(), Counter()
            for u, book in books.items():
                for v, entry in enumerate(book, 1):
                    assert entry["owner"] == addresses[u] and entry["version"] == v
                    if u in readers:
                        if v == len(book):
                            assert entry["kind"] == "debit"
                            assert entry["clock"]["credit"] == v-1
                        else:
                            assert entry["kind"] == "credit"
                            assert entry["contact"][0] == entry["peer"]
                            received[ticket(entry), tuple(entry["owner"])] += 1
                    else:
                        assert entry["kind"] == "debit"
                        assert entry["contact"][0] == entry["owner"]
                        if entry["peer"] in targets:
                            sent[ticket(entry), tuple(entry["peer"])] += 1
            assert sent == received and set(sent.values()) == {1}
            b, k, n, sector, payers = observe.check(row)
            assert k == (settings[3] == 539) + (panel == "dispatch" or settings[4] == 539)
            assert (542 in payers) == (settings[0] and b == 1)
            assert n == len(payers) and sector == n % 3
            if panel == "dispatch" and settings[0]:
                assert (n == 2) == (b != (settings[3] == 539))


def test_information_retained_by_each_reader():
    for reverse in (False, True):
        for panel, common in (("dispatch", [2, 1, 1, 0]), ("four", [2, 3, 2, 0])):
            for col, size in zip(("click", "sector", "count", "payers"), common, strict=True):
                a, b = observe.basis(panel, col, reverse)
                assert len(a.keys() & b.keys()) == size
        a, b = observe.basis("dispatch", "count", reverse)
        assert a == {1: F(1, 2), 2: F(1, 2)} and b == {2: F(1, 2), 3: F(1, 2)}
        a, b = observe.basis("four", "sector", reverse)
        assert a == b == {j: F(1, 3) for j in range(3)}


def test_invert_all_small_preparations():
    # Build all joint histograms directly from individual preparation classes.
    total = 6
    recovered = set()
    for chosen in product(range(3), repeat=total):
        h = tuple(F(chosen.count(i), total) for i in range(3))
        for cut in range(total+1):
            q = tuple(F(chosen[:cut].count(i), total) for i in range(3))
            labels = [(j + (i < cut)) % 3 for i, j in enumerate(chosen)]
            s = tuple(F(labels.count(j), total) for j in range(3))
            assert observe.coupling(s, h, F(cut, total)) == q
            if cut == 3 and h == (F(1, 3),)*3:
                recovered.add(s)
    for i in range(total+1):
        for j in range(total+1-i):
            s = (F(i, total), F(j, total), F(total-i-j, total))
            fit = observe.coupling(s)
            assert (fit is not None) == (max(s)-min(s) <= F(1, 2))
            # Six indivisible preparations add a congruence to the rate test.
            assert (s in recovered) == (fit is not None and (j-i+3) % 3 == 0)
            if fit is not None:
                assert (s in recovered) == all((total*p).denominator == 1 for p in fit)
                assert observe.mix(fit) == s


def test_three_sector_clock():
    for step, (sectors, q) in enumerate(observe.sampled_clock()):
        assert sorted(q) == [0, F(1, 6), F(1, 3)]
        for j, probability in enumerate(sectors):
            assert abs(probability - (1+cos((step-2*j)*pi/3))/3) < 1e-14
    # In units of pi/9 the grid of sector-spread peaks repeats every 3.
    # Both orientations and every alias give all three residue classes.
    for sign, winding in product((-1, 1), range(-8, 9)):
        increment = 2*sign + 6*winding
        assert {(k*increment) % 3 for k in range(3)} == {0, 1, 2}
        for origin in (0, pi/18, pi/9, pi/5):
            readings = [
                [(1+cos(origin+k*increment*pi/9-2*j*pi/3))/3 for j in range(3)]
                for k in range(3)
            ]
            peak = max(max(s)-min(s) for s in readings)
            assert peak >= cos(pi/18)/sqrt(3)-1e-14
            if origin == 0:
                assert abs(peak-cos(pi/18)/sqrt(3)) < 1e-14
