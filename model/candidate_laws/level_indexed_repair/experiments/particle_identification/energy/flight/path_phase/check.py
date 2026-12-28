"""Check which conditional phase comparisons two measured pairs of paths can resolve."""

from collections import Counter
from fractions import Fraction
import gzip
import json
import math
from pathlib import Path
import runpy


FLIGHT = Path(__file__).resolve().parent.parent


def paid_path(books, start):
    """Follow the one excess, consuming the two endpoint words at every step."""
    events = {int(key): iter(bytes.fromhex(row["words"])) for key, row in books.items()}
    path = [start]
    while (issue := next(events[path[-1]], None)) is not None:
        payer = path[-1]
        side, payload = issue & 7, issue >> 3
        assert side < 3
        payee = books[str(payer)]["near"][side]
        receipt = next(events[payee])
        slot = (receipt & 7) - 3
        assert 0 <= slot < 3 and books[str(payee)]["priority"][slot] == payer
        assert receipt >> 3 == payload and payer % 2 != payee % 2
        path.append(payee)
    assert all(next(entries, None) is None for entries in events.values())
    return path


def oriented_edges(path):
    """Integer coefficients of arbitrary reciprocal link phases, one per edge."""
    counts = Counter()
    for a, b in zip(path, path[1:]):
        counts[tuple(sorted((a, b)))] += 1 if a < b else -1
    return {edge: count for edge, count in counts.items() if count}


def phase_interval(words):
    # Both settings are strictly in the fourth quadrant. Sine and cosine increase there.
    s, c = words["sine"], words["cosine"]
    gain = 2**23 - 1
    assert -gain < s < 0 < c < gain
    low = max(math.asin((s - 0.5) / gain), -math.acos((c - 0.5) / gain))
    high = min(math.asin((s + 0.5) / gain), -math.acos((c + 0.5) / gain))
    assert low <= high
    return low, high


def run():
    flights = json.loads(gzip.decompress((FLIGHT / "books.json.gz").read_bytes()))
    paths = {
        r["launch"]: paid_path(r["phases"]["flight"], 3108)
        for r in flights["trials"] if r["muted"] and r["setting"] == "locked4"
    }
    direct, detour = paths["short"], paths["detour"]
    assert direct == [3108, 3289, 3110, 2937]
    assert detour == [3108, 3289, 3472, 3289, 3110, 2937]
    assert oriented_edges(direct) == oriented_edges(detour)

    # The existing independent reader decodes every converter bit from the payers at 2603.
    runpy.run_path(str(FLIGHT / "phase_read.py"))["run"]()
    archive = json.loads(gzip.decompress((FLIGHT / "quadratures.json.gz").read_bytes()))
    words = archive["report"]["decoded"]
    assert words["short/locked4"] == words["detour/locked4"]
    low, high = phase_interval(words["short/locked4"])
    later_low, later_high = phase_interval(words["short/local5"])
    # The derivative of sin is >= (c - 1/2)/gain throughout the interval.
    safe_width = Fraction(2, 2 * words["short/locked4"]["cosine"] - 1)
    assert safe_width == Fraction(2, 14846947)
    assert 0 < high - low < float(safe_width)
    assert later_high - low < -0.1211037 and later_low - high > -0.1211041

    spin = FLIGHT.parents[1] / "matter/spin/readings.json"
    arcs = json.loads(spin.read_bytes())["opposedHalfTurns"]
    arc_paths = {}
    for label, arm in arcs.items():
        tickets = arm["tickets"]
        path = [(tickets[0][0], tickets[0][1])]
        for row in tickets:
            payer, payee = (row[0], row[1]), (row[5], row[6])
            assert payer == path[-1] and payer[1] != payee[1]
            path.append(payee)
        arc_paths[label] = path
    plus, minus = arc_paths["1/False"], arc_paths["-1/False"]
    assert len(plus) == len(minus) == 5 and plus[0] == minus[0] and plus[-2:] == minus[-2:]
    assert plus == arc_paths["1/True"] and minus == arc_paths["-1/True"]
    loop = plus[:-1] + minus[-3::-1]
    assert loop[0] == loop[-1] and len(set(loop[:-1])) == 6
    assert len(oriented_edges(loop)) == 6
    assert arcs["1/False"]["approach"]["words"] == [11, 9]
    assert arcs["-1/False"]["approach"]["words"] == [13, 9]
    control_order = ("1/False", "-1/False", "1/True", "-1/True")
    assert [arcs[k]["final"]["words"] for k in control_order] == [[11], [11], [27], [11]]
    print(f"3 vs 5 transfers, same oriented edge counts. Reported angle width {high-low:.10g} rad.")
    print(f"Uniform phase per transfer, conditional distance to pi times an integer <= {safe_width / 2} rad.")
    print(f"Receiver dwell control [{later_low-high:.9f}, {later_high-low:.9f}] rad.")
    print("The opposed three-step arcs enclose six distinct edges. The positive marker reaches the outside reader.")


if __name__ == "__main__":
    run()
