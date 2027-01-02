"""Stationary local signs and their squared averages in four free panels."""

from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

RIM = (
    Path(__file__).resolve().parents[3]
    / "phase_transport/half_rate/independent_time/price_current/resting_pair/rim"
)
RELAY = run_path(str(RIM / "relay/read.py"))
PROBE = run_path(str(RIM / "probe/read.py"))
BOOK = RELAY["BOOK"]
J = BOOK["J"]


def panels(extra):
    if extra == 1:
        for (site, arm), books in RELAY["trials"]("one").items():
            yield site, arm, books
    else:
        for site, arm, books in PROBE["histories"](extra):
            if site is not None:
                yield site, arm, books


def powers(signs, origins=4):
    """m uses only samples 0 through m + origins - 1."""
    row = signs
    out = []
    while len(row) >= origins:
        out.append(Q(sum(x * x for x in row[:origins]), origins * 4 ** len(out)))
        row = [x + y for x, y in zip(row, row[1:])]
    return tuple(out)


def predict(prefix, limit):
    # Given a positive measure on [0,1], a vanishing nonnegative
    # polynomial fixes the support. Use only the prefix to predict.
    f0, f1, f2 = prefix[:3]
    assert f0 == 1
    if f2 == f1**2:
        # (lambda - f1)^2
        return tuple(f1**k for k in range(limit))
    x = f2 / f1
    assert 0 < x <= 1 and prefix[3] - 2 * x * f2 + x**2 * f1 == 0
    # lambda (lambda - x)^2
    assert 0 <= f1 / x <= 1
    return (f0,) + tuple(f1 * x**k for k in range(limit - 1))


def local(y):
    # Inference uses four starts and lags through two, hence P5 through S7.
    def gram(i, j):
        return Q(sum(y[o + i] * y[o + j] for o in range(4)), 4)

    c1, c2 = gram(0, 1), gram(0, 2)
    assert (c1, c2) in {(0, -1), (-1, 1)}
    lag = 1 if c1 == -1 else 2
    projected = list(y[:6])
    for _ in range(3):
        projected.append(-projected[-lag])
    # P8, S8, P9 are disjoint from the calibration block.
    assert tuple(projected[6:]) == y[6:9]
    assert y[6] * y[8] == c2
    for i in range(6):
        for j in range(i, 6):
            assert gram(i, j) == gram(0, j - i)
    return lag


def run():
    chart, address = J["layout"](202, False)
    scores = {}
    for extra in (1, 3, 6, 9):
        panel, changed = {}, Counter()
        for site, arm, books in panels(extra):
            assert (site, arm) not in panel
            words = {v: books[u] for v, u in address.items()}
            bits, flow = J["measure"](chart, words, 9)
            y = tuple(2 * b - 1 for b in bits)
            assert len(y) == 10
            measured = powers(y)
            panel[site, arm] = measured
            if extra == 1:
                lag = local(y)
                assert lag == (1, 2, 2, 1)[arm]
                assert bits[:6] == tuple(
                    map(int, ("101010", "001100", "001100", "010101")[arm])
                )
                guess = predict(powers(y[:6]), 7)
                assert measured[:6] == guess[:6]
                pairs = tuple((f[1], f[5]) for f in flow[:9])
                changed[arm] += pairs != BOOK["EXPECTED"][arm][:9]
                if measured[6] != guess[6]:
                    assert site == 63134 and arm in (1, 2)
                    assert measured[6] == Q(73, 4096)
                    assert bits == (0, 0, 1, 1, 0, 0, 1, 1, 0, 1)
        assert len(panel) == 120
        if extra == 1:
            assert changed == {0: 2, 1: 3, 2: 3, 3: 2}
            print("Raw pair differs by P9", changed)
            # Equal votes across the four preparations, separately at each site.
            for site in BOOK["layout"]()[1]:
                pooled = tuple(
                    sum(panel[site, arm][m] for arm in range(4)) / 4 for m in range(7)
                )
                assert pooled[:4] == (1, Q(1, 4), Q(1, 8), Q(1, 16))
                assert predict(pooled[:4], 6) == pooled[:6]
        else:
            for arm in (1, 2):
                assert panel[63134, arm][:3] == (1, Q(1, 2), Q(3, 16))
                avg = tuple(
                    sum(panel[s, arm][m] for s in BOOK["layout"]()[1]) / 30
                    for m in range(3)
                )
                assert avg == (1, Q(1, 2), Q(119, 480))
                assert avg[2] < avg[1] ** 2
        scores[extra] = Counter()
        for (_, arm), observed in panel.items():
            factor = Q(1, 2) if arm in (1, 2) else Q(0)
            miss = next((m for m, x in enumerate(observed) if x != factor**m), None)
            scores[extra][miss] += 1
        print("Extra", extra, "first failed power through S9", scores[extra])
    assert scores == {
        1: {None: 118, 6: 2},
        3: {None: 112, 2: 2, 6: 6},
        6: {None: 105, 2: 2, 5: 1, 6: 12},
        9: {None: 99, 2: 2, 5: 1, 6: 18},
    }
    rival = powers((1, 1, -1, 1, -1, -1, 1, -1) * 2, 8)
    assert rival[:4] == (1, Q(1, 4), Q(1, 8), Q(3, 32))
    print("Eight-phase control", rival[:4])


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    run()
