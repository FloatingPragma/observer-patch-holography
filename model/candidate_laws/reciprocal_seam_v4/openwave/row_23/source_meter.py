"""One terminal charge bit weighs a cyclic change of the active electric field."""

import json
from pathlib import Path

import networkx as nx
import numpy as np
from scipy.linalg import expm

from ...dynamics import Sector
from ...research.free_records.box import cli
from ..row_02.charged_pair import formation as m
from ..row_02.charged_pair import gap_meter
from ..row_02.charged_pair.meter import bounds, iv, probability

OUT = Path(__file__).with_suffix(".json")
WAITS = 160
EDGE = m.EDGES[8]


def age(u, rho):
    """Sum the binomial delay exactly as a channel, without reading a position."""
    for _ in range(WAITS):
        rho = (rho + u @ rho @ u.conj().T) / 2
    return rho


def contact(f):
    a, b = EDGE
    return Sector([EDGE], {a: 5, b: 0}, [f]).hamiltonian


def trial(f, kick=27, pulse_multiplier=1.0):
    """All six frequencies are unconditional lower-at-1950 probabilities."""
    a, b = m.EDGES[7]
    q = abs(Sector([(a, b)], {a: 5, b: 0}, [-3 - f]).evolve(1)[1]) ** 2
    h = contact(f)
    u = expm(-1j * h)
    p = expm(-1j * (h + pulse_multiplier * (contact(f + kick) - h)))
    rho = age(u, np.diag([1.0, 0.0]))
    out = p @ rho @ p.conj().T
    rates = [
        q,
        q * abs(u[0, 0]) ** 2,
        q * abs((u @ u)[0, 0]) ** 2,
        q * rho[0, 0].real,
        q * out[0, 0].real,
        q * age(u, out)[0, 0].real,
    ]
    return dict(field=f, kick=kick, inner=[round(float(x), 12) for x in rates])


def meter(row):
    """No electric coefficient, detuning, exchange angle or packed line as input."""
    q, one, two, pre, post, late = map(probability, row["inner"])
    if q.a <= 0:
        raise ValueError("missing transfer")
    first, second = 1 - one / q, 1 - two / q
    if first.a <= 0.49:
        raise ValueError("unresolved waiting filter")
    c = second / (2 * first) - 1
    angle = iv.atan2(iv.sqrt(1 - c**2), c)
    pad = iv.mpf(["-1e-20", "1e-20"])
    x, z, y = (2 * t / q - 1 + pad for t in (pre, post, late))
    if x.a <= 0 or x.b >= 1 or (x - y).a <= 0:
        raise ValueError("unresolved transition")
    jump = (x - y) / (2 * x)
    work = 3 * row["kick"] * (z - x)
    gap = abs(work) / (iv.sqrt(x) * jump)
    if gap.a <= 0:
        raise ValueError("unresolved work")
    return angle, gap, x, work, jump


def candidates(a, gap):
    """All positive electric rates up to one radian per squared flux unit."""
    if not 0 < gap.a <= gap.b < 180:
        raise ValueError("outside search envelope")
    result = []
    for i in range(30):
        for sign in (-1, 1):
            z = (2 * iv.pi * i + sign * a) / gap
            if z.b > 0 and z.a <= 1:
                result.append(z)
    return result


def intersect(left, right):
    return [
        iv.mpf([max(x.a, y.a), min(x.b, y.b)])
        for x in left
        for y in right
        if max(x.a, y.a) <= min(x.b, y.b)
    ]


def fit(rows):
    readings = [meter(row) for row in rows]
    first, other = [candidates(a, gap) for a, gap, *_ in readings]
    choices = intersect(first, other)
    if len(choices) != 1:
        raise ValueError("no unique common unit")
    return choices[0]


def infer(row, unit):
    a, gap, x, work, jump = meter(row)
    return dict(
        aliases=len(candidates(a, gap)),
        folded_angle=bounds(a),
        transition=bounds(jump),
        electric_work=bounds(work),
        gap_in_squares=bounds(gap),
        detuning_in_squares=bounds(iv.sign(work) * iv.sqrt(x) * gap),
        exchange=bounds(unit * gap * iv.sqrt(1 - x) / 2),
        predicted_pair=bounds(unit * gap * (1 - iv.sqrt(1 - x))),
    )


def read(mounted=False):
    links = m.waves.wiring(mounted)
    assert 8 in m.visits(links)[0]
    graph = nx.Graph(sorted(links))
    graph.remove_edges_from(m.EDGES)
    a, b = EDGE
    loop = [a] + nx.shortest_path(graph, b, a)
    rows = [trial(-1), trial(0), trial(-2, -27), trial(-3, -27)]
    unit = fit(rows[:2])
    saved = json.loads(Path(m.__file__).with_name("gap.json").read_text())
    for row in rows:
        field = row["field"]
        base = m.preparation(field, -3 - field)[1][0]
        m.supply(links, m.exterior(links, base))
        row["measured"] = infer(row, unit)
        bank = next(p for p in saved["panels"] if p["field"] == field)
        row["held_phase"] = bounds(gap_meter.gap(bank["filtered"]))
    return dict(
        release=m.step.s.RELEASE,
        manifest_sha256=m.step.PIN,
        holders=list(m.PATH),
        loop=loop,
        delay_coins=WAITS,
        coefficient=bounds(unit),
        panels=rows,
        changed_pulse=trial(-1, pulse_multiplier=1.25),
        equal_fee=saved["equal_price"],
        held_with_fee=bounds(gap_meter.gap(saved["equal_filtered"])),
    )


if __name__ == "__main__":
    cli(read, __file__)
