"""Same BC return work and outside records, different free contact gaps."""

from collections import defaultdict
from fractions import Fraction as F
import json
from math import hypot, sin
from pathlib import Path

from ...dynamics import PHASE_DENOMINATOR, RATE
from ..row_26 import rail_flux as rf
from ..row_27 import rail_match

OUT = Path(__file__).with_suffix(".json")
CHI = F(1, PHASE_DENOMINATOR)
# One signed multiplicity per face, keyed by a dart on its oriented boundary.
CYCLES = (
    (1597177736, 1597177784, 1),
    (1597177781, 1597177783, 7),
    (1597177428, 1597177431, 1),
    (1597177408, 1597177411, -5),
    (1597177733, 1597177735, 2),
    (1597177749, 1597177757, 8),
    (1597177768, 1597177780, -3),
    (1597177448, 1597177460, 1),
    (1597177762, 1597177809, -2),
)


def survey():
    settled = json.loads(rf.OUT.with_name("settled_bc.json").read_text())
    chart = json.loads(rf.OUT.read_text())
    reg = json.loads(rail_match.OUT.read_text())
    assert chart["chart_sha256"] == reg["chart_sha256"] == rail_match.CHART
    assert settled["order"] == rail_match.NAMES and settled["types"][2:4] == [5, 4]
    assert settled["edges"][2]["settled_swap_if_applied"] == 3
    homes = settled["guide"]
    bc = tuple(homes[2:4])
    graph = rf.Chart({i: row for i, *row in chart["adjacency"]})
    taps = [bc, *(tuple(reg["panels"][a]["tap"]) for a in "PQ")]
    for tap in taps:
        list(graph.series(tap, 2))  # Include all faces needed at two writes.
    # Illustrative balanced exterior. The eleven charges sum to -1.
    q = settled["settled_charge"].copy()
    field = {}
    for i, j, *_ in reversed(reg["edges"]):
        field[homes[i], homes[j]] = -q[j]
        q[i] += q[j]
    assert q[0] == -1 and field[bc] == 0
    outside = 1597177765
    assert outside in graph.rows[homes[0]] and outside not in homes
    field[homes[0], outside] = -1
    return graph, taps, field


def replay(graph, taps, field, scale, delta):
    """Direct forward magnetic and electric writes with opposite BC bookings."""
    e = defaultdict(F)

    def add(edge, inc):
        e[edge] += inc
        e[edge[::-1]] -= inc

    for edge, value in field.items():
        add(edge, value)
    for u, v, weight in CYCLES:
        for edge in graph.boundary[graph.face(u, v)]:
            add(edge, scale * weight)
    b = [F(0)] * len(graph.area)
    bc = taps[0]
    records = [[e[tap] for tap in taps]]
    work = F(0)
    for signed in (delta, -delta):
        for i, boundary in enumerate(graph.boundary):
            b[i] -= sum(e[d] for d in boundary) / 3
        for i, boundary in enumerate(graph.boundary):
            for edge in boundary:
                add(edge, b[i] / (3 * graph.area[i]))
        cross = sum(
            sign * b[i] / (3 * graph.area[i])
            for sign, i in [(1, graph.face(*bc)), (-1, graph.face(*bc[::-1]))]
        )
        work += CHI * signed * (2 * e[bc] + signed - cross)
        add(bc, signed)
        records.append([e[tap] for tap in taps])
    return work, list(zip(*records))


def contact(e):
    """One isolated unbooked write on separate copies with faces parked."""
    d = float(CHI * (6 * e + 9) / 2)
    w = hypot(RATE, d)
    hop = (RATE * sin(w) / w) ** 2
    odd = 0.5 - hop * d / RATE
    inferred = RATE * (0.5 - odd) / hop
    return dict(hop=hop, odd=odd, gap=2 * hypot(RATE, inferred))


def report():
    args = survey()
    rows = []
    for scale in (0, 1, 3):
        work, (bc, p, q) = replay(*args, scale, 3)
        _, (off, _, qoff) = replay(*args, scale, 0)
        assert work == -3 * CHI * (bc[2] - bc[0])
        rows.append(
            dict(
                E=int(bc[0]),
                BC_after=list(map(str, bc[1:])),
                P=list(map(str, p)),
                Q=list(map(str, q)),
                Q2_difference=str(q[2] - qoff[2]),
                work=str(work),
                corrected=str(work + 3 * CHI * (off[2] - off[0])),
                free={k: round(v, 12) for k, v in contact(bc[0]).items()},
            )
        )
    return rows


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
