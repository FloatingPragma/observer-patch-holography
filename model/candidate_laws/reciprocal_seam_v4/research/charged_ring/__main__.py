"""Replay the source comparisons, spin controls and single-charge reading."""

import json

import numpy as np

from . import clock, exact, frames, fusion, orders, pulse, spin
from .release import Ring, infer
from .selection import controller, selection
from .wiring import OPENINGS, Source, fields


def experiment(parity):
    s = Ring(parity)
    meter = clock.measure(s)
    directions = {r["seat"] for r in meter["readings"] if r["sampled"][0] > 0}
    if len(directions) != 1 or any(a <= 0 <= b for a, b in
                                    (r["sampled"] for r in meter["readings"])):
        raise ValueError("Both store clocks must resolve the upper line")
    upper, = directions
    c = spin.Cell(s, upper)
    half = spin.half_turns()[0][0]
    return dict(parity=parity, measured_upper=upper, clock=meter,
                moving=s.motion().tolist(), fitted=infer(s.motion()),
                stores=[c.scale(j) for j in (12, 13)], pulse=pulse.compare(s, upper),
                two_half_turns=c.compare(half @ half), reversed=c.compare(spin.compare_orders()),
                five_vertex_turns=c.compare(np.linalg.matrix_power(frames.vertex(0), 5)),
                exchange=c.exchange(), scalar_translation=orders.turns(s, upper))


def source(layout):
    records = []
    for o in OPENINGS:
        arm = Source(1, o, layout=layout)
        records.append(dict(chance=float(abs(o.amplitude)**2), comparisons=len(arm.journal),
                            electric_squares=[str(t[3]) for t in arm.journal]))
    return dict(layout=layout, comparison=selection(layout), openings=records,
                squares=[str(w.dot(w)) for w in fields(1, layout)],
                alternating=Ring(layout=layout).controls())


def run():
    controls = [controller(o) for o in OPENINGS]
    return dict(layouts=[source(layout) for layout in ("paired", "opposite", "rim")],
                controls=controls,
                seven=orders.report(Ring()), fusion=[fusion.audit(k) for k in range(2, 15)],
                frames=frames.census(), exact=exact.verify(),
                cases=[experiment(p) for p in sorted({c["parity"] for c in controls})])


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, allow_nan=False))
