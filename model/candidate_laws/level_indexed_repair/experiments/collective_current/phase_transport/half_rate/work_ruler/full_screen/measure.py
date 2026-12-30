"""Read the native bids, cross-check independent ordered books and test the forecasts."""

from fractions import Fraction as F
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LIMIT = run_path(str(HERE / "read.py"))
GRID = LIMIT["CONTACT"]["GRID"]
STATIONS = LIMIT["CONTACT"]["CENTRES"]
PAIRS = LIMIT["PAIRS"]
CASES = ((4096, 220), (16384, 220), (2097152, 220), (2097152, 300))
# Outward-rounded predictions entered before these purchases were opened.
PREDICTIONS = (
    (F("1.3057309"), F("1.3057606"), 116),
    (F("1.6797768"), F("1.6798996"), 232),
    (F("1.3058870"), F("1.3059191"), 121),
)


def load(path):
    with gzip.open(path, "rt") as stream:
        return json.load(stream)


def paid_comparison(row, dose, journal=None):
    roster, chart = row["roster"], row["chart"]
    assert roster == sorted(set(roster)) and set(map(int, chart)) == set(roster)
    issues, incoming = {}, {}
    blank = row["runs"]["None/0"]
    for raw, data in row["runs"].items():
        name, quantity = raw.split("/")
        buyer = None if name == "None" else int(name)
        assert int(quantity) == (dose if buyer is not None else 0)
        pay = dict(zip(roster, data["issues"], strict=True))
        zero = dict(zip(roster, blank["issues"], strict=True))
        marginal = {
            u: [a - b for a, b in zip(pay[u], zero[u], strict=True)] for u in roster
        }
        assert all(x >= 0 for x in sum(marginal.values(), []))
        assert data["natural"] + data["artificial"] == blank["natural"] + blank[
            "artificial"
        ] + int(quantity)
        assert 0 <= data["lastFiredShell"] <= row["radius"]
        for u in STATIONS:
            neighbours = [GRID["door"](202, u, k)[0] for k in range(3)]
            assert neighbours == chart[str(u)]
            arrived = sum(marginal[v][chart[str(v)].index(u)] for v in neighbours)
            sent = sum(marginal[u])
            assert sent == arrived + (int(quantity) if buyer == u else 0)
            issues[u, buyer] = sent
            incoming[u, buyer] = arrived
        if journal is not None:
            books = journal[raw]
            assert set(books) == set(chart)
            for u in roster:
                order, words = books[str(u)]
                assert sorted(order) == sorted(chart[str(u)])
                word = bytes.fromhex(words)
                assert all((w & 7) < 6 for w in word)
                assert [sum((w & 7) == k for w in word) for k in range(3)] == pay[u]
                if u in STATIONS:
                    for k, v in enumerate(order):
                        port = chart[str(v)].index(u)
                        source = bytes.fromhex(books[str(v)][1])
                        assert [w >> 3 for w in source if (w & 7) == port] == [
                            w >> 3 for w in word if (w & 7) == 3 + k
                        ]

    def read_meter(counts):
        return {
            pair: F(counts[i, i] + counts[j, j] - counts[i, j] - counts[j, i], 3 * dose)
            for pair in PAIRS
            for i, j in [pair]
        }

    measured = read_meter(issues)
    raw_clock = read_meter(incoming)
    assert all(raw_clock[pair] == measured[pair] - F(2, 3) for pair in PAIRS)
    return measured, raw_clock


def audit():
    bounds = LIMIT["audit"](load(HERE / "potentials.json.gz"))
    for pair, (lo, hi, coef) in zip(PAIRS, PREDICTIONS, strict=True):
        lower, upper, error = bounds[72][pair]
        assert lo <= lower <= upper <= hi and 0 < error <= coef
        assert bounds[24][pair][1] - bounds[24][pair][0] > 100 * (upper - lower)
    left, outer, right = PREDICTIONS
    held = 2097152
    assert left[1] + F(left[2], held) < right[0] - F(right[2], held)
    # A positive Gram determinant is certified even with the finite-dose errors.
    a, c, b = [(lo - F(err, held), hi + F(err, held)) for lo, hi, err in PREDICTIONS]
    assert min(a[0], b[0], c[0]) > 0
    assert 4 * a[0] * b[0] > max(abs(a[0] + b[0] - c[1]), abs(a[1] + b[1] - c[0])) ** 2
    results = {}
    for dose, radius in CASES:
        row = load(HERE / f"purchase-{dose}-{radius}.json.gz")
        assert row["radius"] == radius
        assert set(row["runs"]) == {"None/0", *(f"{u}/{dose}" for u in STATIONS)}
        measured, raw_clock = paid_comparison(
            row, dose, load(HERE / "ordered-4096.json.gz") if dose == 4096 else None
        )
        if (dose, radius) == (held, 220):
            assert all(row["runs"][f"{u}/{dose}"]["artificial"] > 0 for u in STATIONS)
        else:
            assert all(
                r["artificial"] == 0 and r["lastFiredShell"] < radius
                for r in row["runs"].values()
            )
            for pair, (lo, hi, coef) in zip(PAIRS, PREDICTIONS, strict=True):
                assert lo - F(coef, dose) <= measured[pair] <= hi + F(coef, dose)
                assert raw_clock[pair] < lo - F(coef, dose)
        results[dose, radius] = measured
        print(
            dose,
            radius,
            [int(measured[p] * 3 * dose) for p in (PAIRS[0], PAIRS[2], PAIRS[1])],
            3 * dose,
        )
    assert results[held, 220] == results[held, 300]
    for dose, side in ((4096, 1), (16384, -1), (held, -1)):
        row = results[dose, 300 if dose == held else 220]
        assert (row[PAIRS[0]] - row[PAIRS[2]]) * side > 0
    return results


if __name__ == "__main__":
    assert __debug__
    audit()
