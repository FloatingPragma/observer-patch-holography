"""Separate two GH source contrasts using four consecutive signed tag readings."""

from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path

from . import tag_triangle as tri
from ..row_26 import temporal_edge as h

OUT = Path(__file__).with_suffix(".json")
e = tri.e


def links(triangle):
    return tuple(
        a + b for a, b in zip(triangle, triangle[1:] + triangle[0], strict=True)
    )


def taps(source, edge, size, classical=False):
    """Use one launch per copy and read only at the selected receiver stop."""
    a, b = edge
    front = e.trace_front(a, b, 0, 17)
    end = front + size - 1
    need = {b}
    plan = []
    for mark in range(end, 0, -1):
        drop = "".join(sorted(set(e.ID[:-1]) - need))
        turns = [pair for pair in e.LAYERS[(mark - 1) % 5] if need.intersection(pair)]
        for pair in turns:
            need.update(pair)
        plan.append((turns, drop))
    rho = e.label(source, a, True)
    result = []
    for mark, (turns, drop) in enumerate(reversed(plan), 1):
        for pair in turns:
            rho = e.gate(rho, pair, int(not classical))
        rho = e.clear(rho, drop)
        if mark >= front:
            result.append(3 * e.tr(e.hit(rho, b)) / 2)
    return result


def measure(source, classical=False):
    runs = {}
    for cycle, size in (("CDI", 4), ("CDE", 2)):
        for direction in (cycle, cycle[::-1]):
            for edge in links(direction):
                if edge not in runs:
                    runs[edge] = taps(source, edge, size, classical)
    return runs


def coefficients(runs, triangle, count):
    """Logarithmic coefficients after removing the first power and amplitude."""

    def term(edge):
        a, b, c = [x / runs[edge][0] for x in runs[edge][1 : count + 1]] + [F(0)] * (
            3 - count
        )
        return a, b - a * a / 2, c - a * b + a**3 / 3

    return tuple(
        sum(
            sign * term(edge)[k] for sign in (1, -1) for edge in links(triangle[::sign])
        )
        for k in range(count)
    )


def shift(runs, blank, triangle, count):
    a, b = [coefficients(r, triangle, count) for r in (runs, blank)]
    return tuple(x - y for x, y in zip(a, b, strict=True))


def infer(runs, blank):
    """Uses only C,D,I. Predict the independent E and two H comparisons."""
    one, two, three = shift(runs, blank, "CDI", 3)
    b = three - two / 2
    x = 256 * b / (9 - 12 * b)
    y = -64 * two - 3 * x / 2
    return dict(
        first=one,
        second=two,
        third=three,
        x=x,
        y=y,
        predict_CDE=-two,
        predict_reset=h.J - x / 192,
        predict_live=h.J - (x + y) / 192,
    )


def sources():
    return dict(
        blank=h.prepare(h.J, "GH"),
        low=h.prepare(F(1, 6), "GH"),
        high=h.prepare(F(1, 2), "GH"),
        hidden_low=h.hidden(F(5, 24)),
        hidden_high=h.hidden(F(11, 24)),
    )


def report():
    raw = h.OUT.read_bytes()
    assert json.loads(raw) == json.loads(json.dumps(h.report(), default=str))
    records = {name: measure(s) for name, s in sources().items()}
    blank = records["blank"]
    panels = {}
    for name, data in records.items():
        derived = infer(data, blank)
        outside = shift(data, blank, "CDE", 1)[0]
        panels[name] = dict(taps=data, inferred=derived, observed_CDE=outside)
    return dict(
        scope="Live signed colour responses at matched local marks. No proper time or area calibration.",
        manifest_sha256=e.reg.DIGEST,
        temporal_edge_sha256=sha256(raw).hexdigest(),
        stations={site: e.guide.HOMES[site] for site in "CDEGHI"},
        fronts={edge: e.trace_front(*edge, 0, 17) for edge in blank},
        panels=panels,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, default=str, allow_nan=False))
