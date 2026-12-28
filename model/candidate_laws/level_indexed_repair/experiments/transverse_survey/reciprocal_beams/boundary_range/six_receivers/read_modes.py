"""Reconstruct the exit instrument, its decay modes and the two range contrasts."""

from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as Q
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))
from read_beams import AMP, CUT, after_source, book, incidence, load  # noqa: E402

RING = (13, 4, 15, 30, 47, 26)
GATES = (24, 1, 28, 51, 70, 45)
IDENTITY = [[Q(i == j) for j in range(6)] for i in range(6)]


def dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def mul(a, b):
    cols = list(zip(*b, strict=True))
    return [[dot(row, col) for col in cols] for row in a]


def diff(a, b):
    return [x - y for x, y in zip(a, b, strict=True)]


def dsq(a, b):
    d = diff(a, b)
    return dot(d, d)


def response_modes(p):
    # Spectral certificates from the measured matrix alone. Idempotence,
    # orthogonality and full total rank exclude additional eigenvalues.
    gains = (Q(1), Q(1, 2), Q(1, 4), Q(1, 5))
    results = []
    for g in gains:
        projector = IDENTITY
        for other in gains:
            if other != g:
                f = [
                    [(v - other * IDENTITY[i][j]) / (g - other) for j, v in enumerate(row)]
                    for i, row in enumerate(p)
                ]
                projector = mul(projector, f)
        assert mul(projector, projector) == projector
        assert projector == [list(r) for r in zip(*projector, strict=True)]
        assert mul(p, projector) == [[g * x for x in row] for row in projector]
        results.append(projector)
    assert [sum(m[i][i] for i in range(6)) for m in results] == [1, 2, 2, 1]
    assert all(
        sum(m[i][j] for m in results) == IDENTITY[i][j] for i in range(6) for j in range(6)
    )
    return dict(zip(gains, results, strict=True))


def measure(sites, raw, origin=None, hold=None, complete=True):
    words = book(raw)
    rows, _, _, sent, hits, _, _ = incidence(sites, words)
    assert sent.keys() == hits.keys()
    flow = Counter((t[0], rows[idx][0]) for t, idx in hits.items())
    counts = [flow[h, g] for h, g in zip(RING, GATES, strict=True)]
    for h in RING:
        inward = sum(n for (u, v), n in flow.items() if v == h)
        outward = sum(n for (u, v), n in flow.items() if u == h)
        if h == hold:
            assert outward == 0
        else:
            assert outward == inward + (origin[1] if origin and origin[0] == h else 0)
            if hold is None and complete:
                assert len({flow[h, v] for v in sites[h]["near"]}) == 1
    return counts, flow, rows


def shape(p, projector):
    x = mul(p, projector)
    y = projector
    assert all(
        all(3 * x[j][k] == x[j - 1][k] + x[(j + 1) % 6][k] + y[j][k] for k in range(6))
        for j in range(6)
    )
    excess = sum(dsq(x[i], y[i]) - dsq(x[i], x[i - 1]) for i in range(6))
    a, b, c = dsq(x[0], x[4]), dsq(x[4], y[3]), dsq(x[0], y[3])
    area2 = (4 * a * b - (a + b - c) ** 2) / 16
    return dict(
        rimExcess=str(excess),
        sidesSquared=list(map(str, (a, b, c))),
        ratio=str(a / b),
        normalizedAreaSquared=str(area2 / b**2),
    )


def check():
    data = load(HERE / "books.json.gz")
    trained = None
    changed = {}
    examples = {}
    singles = doubles = holds = 0
    for seed in (1501, 1502):
        prefix = load(
            CUT / "nested_sources/books-202-1501.json.gz"
            if seed == 1501
            else AMP / "parity_report/recovery/held/books.json.gz"
        )
        cold = {int(h): v for h, v in prefix["sites"].items()}
        for m in range(16):
            src = after_source(
                cold, book(prefix["modes"]["location"]["runs"][str(m)]["words"])
            )
            arm = data[f"{seed}/{m}"]
            measured = []
            for j, g in enumerate(GATES):
                n, flow, rows = measure(src, arm[f"gate/{g}"])
                assert (
                    flow[g, RING[j]] == sum(n) == 40
                    and sum(v for (u, _), v in flow.items() if u == g) == 120
                )
                measured.append([Q(x, 40) for x in n])
                singles += 1
            if trained is None:
                trained = measured
            assert measured == trained
            for h in (13, 47):
                n, _, _ = measure(src, arm[f"home/{h}"], (h, 40))
                assert n == [40 * x for x in trained[RING.index(h)]]
                singles += 1
            if m in (0, 3):
                n, flow, _ = measure(src, arm["hold/24"], hold=30)
                stopped = sum(v for (_, h), v in flow.items() if h == 30)
                assert sum(n) + stopped == 40 and n[3] == 0 and stopped > 0
                changed[f"{seed}/{m}"] = dict(exits=n, stopped=stopped)
                holds += 1
                for h in (13, 47):
                    first, second = arm[f"twice/{h}"]
                    captures, _, _ = measure(src, first, (h, 2400))
                    stop = after_source(src, book(first))
                    fresh, flow, rows = measure(stop, second)
                    assert captures == [2400 * x for x in trained[RING.index(h)]]
                    for j, g in enumerate(GATES):
                        spending = sum(
                            v for (payer, _), v in flow.items() if payer == g
                        )
                        assert spending == captures[j] == 3 * flow[g, RING[j]]
                    assert sum(fresh) == 800
                    assert fresh == mul([[Q(n, 3) for n in captures]], trained)[0]
                    doubles += 1
                    if (seed, m, h) == (1502, 0, 13):
                        witness = next(
                            r
                            for r in rows
                            if r[0] == 51 and r[3] >= 3 and r[4][0] == 30
                        )
                        examples = dict(
                            first=captures,
                            second=fresh,
                            firstNewArrivalAt51=witness[:5],
                        )
    assert (singles, doubles, holds) == (256, 8, 4)
    modes = response_modes(trained)
    shapes = {str(g): shape(trained, modes[g]) for g in (Q(1, 2), Q(1, 4), Q(1, 5))}
    assert shapes["1/2"]["sidesSquared"] == ["1/4", "1/4", "3/4"]
    assert shapes["1/4"]["ratio"] == "1/7"
    return dict(
        ring=RING,
        catchers=GATES,
        counts=[[int(40 * q) for q in row] for row in trained],
        singles=singles,
        doublePasses=doubles,
        stoppedControls=changed,
        gainAndShape=shapes,
        secondPassExample=examples,
    )


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions")
    raw = json.dumps(check(), indent=2) + "\n"
    dest = HERE / "readings.json"
    if args.record:
        dest.write_text(raw)
    assert raw == dest.read_text()
    print(
        "Exit matrices, earned second passes, held ranks and triangle comparisons replayed."
    )
