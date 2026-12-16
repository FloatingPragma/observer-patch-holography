"""A pilot crosses the same field that drives the two resonant releases."""

from fractions import Fraction as F
import json
from pathlib import Path

from ..row_26 import free_return as source

OUT = Path(__file__).with_suffix(".json")
DARTS = ((1597177428, 1597177431), (1597177413, 1597177421))
N = 4


def prepare(t):
    panel, (start, _) = source.launch(t)
    g = panel.chart
    taps = {name: tuple(panel.reg["panels"][name]["tap"]) for name in "PQ"}
    for tap in taps.values():
        list(g.series(tap, N))
    return panel, start, taps


def observe(panel, start, taps, dart, sign, active):
    """Forward writes from the actual signed circulation with no intermediate read."""
    g = panel.chart
    e = start.copy()
    for edge in g.boundary[g.face(*dart)]:
        source.outside.add(e, edge, sign)
    z = [F()] * len(g.area)
    homes = panel.faces["homes"]
    initial = {homes[x]: k for x, k in zip(source.pw.ORDER, source.TYPES, strict=True)}
    stocks = initial.copy()
    source.check_charges(e, stocks)
    readings = {k: [e[tap]] for k, tap in taps.items()}
    increments = []
    for n in range(1, N + 1):
        old = e
        e, z = source.balance.step(g, (e, z))
        if n <= 2:
            if active:
                jumps = [source.release(panel, edge, e, stocks) for edge in panel.pairs]
                assert jumps == ([4, -4] if n == 1 else [-4, 4])
                source.check_charges(e, stocks)
            increments.append([e[d] - old[d] for d in source.outside.LINKS])
        for k, tap in taps.items():
            readings[k].append(e[tap])
    assert stocks == initial
    return readings, panel.infer(increments)


def contrast(plus, minus):
    return [(a - b) / 2 for a, b in zip(plus, minus, strict=True)]


def parity(plus, blank, minus):
    """The two channels of AdaptiveOpticalReadout.record at every matched write."""
    result = []
    for a, b, c in zip(plus, blank, minus, strict=True):
        signed = a - b
        even = (a * a + c * c - 2 * b * b) / 4
        assert signed == b - c and even == signed * signed / 2
        result.append((signed, even))
    return result


def route(panel, start, taps, dart, t):
    raw = {}
    for active in (False, True):
        for sign in (-1, 0, 1):
            records, inferred = observe(panel, start, taps, dart, sign, active)
            assert inferred == (
                (4, -4, t, 0) if active else (0, 0, t - F(4, 3), -F(4, 3))
            ), inferred
            raw[active, sign] = records
    result = {}
    for k in taps:
        off, on = [contrast(raw[b, 1][k], raw[b, -1][k]) for b in (False, True)]
        assert on == off
        off_channels, on_channels = [
            parity(*(raw[b, s][k] for s in (1, 0, -1))) for b in (False, True)
        ]
        assert off_channels == on_channels
        pair = [raw[b, 1][k][3] for b in (False, True)]
        beat = sum((1 if b else -1) * s * raw[b, s][k][3] ** 2 for b, s in raw) / 4
        result[k] = dict(
            pilot=list(map(str, on)),
            even_energy=[str(y) for _, y in on_channels],
            blank_third=[str(raw[b, 0][k][3]) for b in (False, True)],
            third={
                ("active" if b else "parked"): [str(raw[b, s][k][3]) for s in (-1, 1)]
                for b in (False, True)
            },
            source_third=str(pair[1] - pair[0]),
            square_beat=str(beat),
        )
    p = list(map(F, result["P"]["pilot"]))
    return dict(dart=list(dart), records=result, late_ratio=str(p[4] / p[3]))


def report():
    t = 1
    p, e, taps = prepare(t)
    rows = [route(p, e, taps, d, t) for d in DARTS]
    variants = {}
    for other in (-1, 0):
        other_panel, other_start, other_taps = prepare(other)
        same = [route(other_panel, other_start, other_taps, d, other) for d in DARTS]
        checks = []
        for baseline, test in zip(rows, same, strict=True):
            for k in taps:
                for key in ("pilot", "even_energy", "square_beat", "source_third"):
                    assert baseline["records"][k][key] == test["records"][k][key]
            checks.append(test["records"]["P"]["blank_third"])
        variants[str(other)] = checks
    return dict(
        t=t,
        held_P_blanks=variants,
        taps={k: list(v) for k, v in taps.items()},
        routes=rows,
        ratio_difference=str(F(rows[1]["late_ratio"]) - F(rows[0]["late_ratio"])),
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
