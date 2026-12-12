"""Calibrate one charged exposure on a matched blank and compare two free ages."""

import argparse
from collections import defaultdict
from fractions import Fraction as Q
from hashlib import sha256
from functools import cache
import json
from pathlib import Path

import networkx as nx
import numpy as np

from ....recurrence import read as rec
from .. import read as ground

HERE = Path(__file__).resolve().parent
tr = ground.tr
EPS = Q(5, 10**10)  # absolute probability error per setting
ANGLE = 18 * EPS + Q(1, 10**12)  # two settings plus printed decimals
HAND = Q(1, 10**5)
HORIZON = 3000


def short_word(g, path, pair, station):
    """Reproduce the installed route up to omission of the spectator crossing."""
    u, v = pair
    extra = station["route"]["spectator"]
    dock = station["route"]["docks"]
    _, _, b, j = path["sites"]
    weak = path["reserve"][-1]
    short = g.copy()
    short.remove_edge(u, v)
    walk = ground.walk  # an endpoint transposition along the canonical shortest path
    word = walk(short, dock[0], extra) + walk(short, dock[1], u) + walk(short, weak, v)
    rear = g.subgraph(set(g) - {extra, u})

    def through(start, tail):
        full = walk(rear, start, v)
        chain = full[: (len(full) + 1) // 2] + tail
        return chain + chain[-2::-1]

    spectator = through(b, [(v, u), (u, extra)])
    test = through(j, [(v, u)])

    def digest(w):
        return sha256(json.dumps(w).encode()).hexdigest()

    assert digest(word + spectator + test) == station["route"]["word_sha256"]
    word += test
    for incoming in range(7):
        nodes = {x for hop in word for x in hop} | {b}
        stock = {x: x % 7 for x in nodes}
        stock.update({u: incoming, dock[0]: 0, dock[1]: 0, j: 1, b: 2, weak: 5})
        tags = {x: x for x in nodes}
        field = defaultdict(int)
        for a, d in word:
            assert g.has_edge(a, d)
            sign = 1 if a < d else -1
            key = tuple(sorted((a, d)))
            branch = tr.ball.swap_term(stock[a], stock[d], sign * field[key])
            field[key] = sign * branch.flux
            stock[a], stock[d] = branch.left, branch.right
            tags[a], tags[d] = tags[d], tags[a]
        assert (tags[u], tags[v], tags[b]) == (j, weak, b)
        assert field[u, v] == 1 and stock[extra] == 0
    return dict(exchanges=len(word), sha256=digest(word))


def shifted_blank(var):
    # This is the only new bank. Integrate the two actual order phases on c5.
    points, weights = np.polynomial.hermite.hermgauss(24)
    e = points * np.sqrt(2 * var)
    left, right = [np.exp(-1j * (e + a) ** 2 / 108) for a in (1, -3)]
    return [
        round(
            float(weights @ abs(left - phase * right) ** 2 / (12 * np.sqrt(np.pi))), 14
        )
        for phase in (1, 1j)
    ]


def vector(rates):
    a, b = map(lambda x: Q(str(x)), rates)
    z = (1 - 6 * a, 6 * b - 1)
    if sum(t * t for t in z) < Q(98, 100) ** 2:
        raise ValueError("Unresolved phase at the stated precision")
    return z


def angle(a, b):
    # Principal angle of z_a conjugate(z_b), certified to <1e-12.
    x, y = vector(a)
    u, v = vector(b)
    dot = x * u + y * v
    if dot <= 0:
        raise ValueError("Outside the small-angle reader")
    t = (y * u - x * v) / dot
    if abs(t) >= Q(1, 10):
        raise ValueError("Outside the small-angle reader")
    raw = sum((-1) ** k * t ** (2 * k + 1) / (2 * k + 1) for k in range(6))
    assert abs(t) ** 13 / 13 < Q(1, 10**13)
    return Q(round(raw * 10**13), 10**13)


def decode(rates):
    # Neither charge response coefficient, covariance, true signal nor age is read.
    z, q, w = rates
    gain = angle(z, q)
    motion = angle(w, z)
    if gain <= ANGLE:
        raise ValueError("No resolved positive calibration")
    return gain, motion


def ages(levels, gain, motion, spread=1):
    return [
        n
        for n, d in enumerate(levels)
        if abs(motion - gain * d) <= spread * ANGLE * (1 + abs(d))
    ]


@cache
def phase_series(gain):
    assert 2 * HORIZON * gain <= 512
    return tuple(Q(rec.phase(n * gain / 16), rec.SCALE) for n in range(HORIZON + 1))


def counts(measured, gain, spread=1):
    # P is periodic. Check every integer, including long waits off the first branch.
    return [
        n
        for n, p in enumerate(phase_series(gain))
        if abs(measured - p)
        <= spread * (HAND + Q(57, 5) * n * ANGLE / 16 + Q(3, rec.SCALE))
    ]


def arrivals():
    m = json.loads((tr.ray.marker.FIELD / "manifest.json").read_bytes())
    assert (
        m["ticks"] == HORIZON
        and m["initial_face_field"] == 0
        and m["field_step"] == "1/3"
    )
    # Same five nuisance currents in both arms cancel by linearity.
    levels = {i: [] for i in (51, 1)}
    den = 1
    for cols in rec.columns(m, [71]):
        for i, v in levels.items():
            value = -3 * cols[i][0]
            assert abs(value) < den
            v.append(Q(value, den))
        den *= 9
    return levels


def evidence(levels, rates, hand):
    gain, motion = decode(rates)
    event = ages(levels, gain, motion)
    assert event == ages(levels, gain, motion, 2) and len(event) == 1
    n = event[0]
    hand_event = counts(hand, gain)
    assert hand_event == counts(hand, gain, 2) == event
    for other in (n - 1, n + 1):
        altered = Q(rec.phase(other * gain / 16), rec.SCALE)
        assert other in counts(altered, gain) and n not in counts(altered, gain)
    distance, alternative = min(
        (abs(d - levels[n]), i) for i, d in enumerate(levels) if i != n
    )
    missed = min((abs(hand - p), i) for i, p in enumerate(phase_series(gain)) if i != n)
    return dict(
        gain=str(gain),
        motion=str(motion),
        alpha=round(float(gain / 16), 12),
        field=round(float(motion / gain), 12),
        field_error_bound=round(
            float(ANGLE * (1 + abs(motion / gain)) / (gain - ANGLE)) + 1e-12, 12
        ),
        hand=float(hand),
        field_age=n,
        hand_count=hand_event[0],
        nearest_field_age=alternative,
        signed_gap_floor_1e14=distance * 10**14 // 1,
        nearest_hand_count=missed[1],
        hand_gap_floor_1e14=missed[0] * 10**14 // 1,
    )


def audit(root=None):
    prior = ground.audit(root)
    assert json.loads(json.dumps(prior)) == json.loads(
        (ground.HERE / "record.json").read_bytes()
    )
    sharp = json.loads((tr.HERE / "record.json").read_bytes())
    access = json.loads((tr.HERE / "access.json").read_bytes())
    path = tr.ball.path(None)
    g = tr.ball.pilot.geometry()[6]
    g.remove_nodes_from(access["blocked"])
    g = g.subgraph(nx.node_connected_component(g, path["sites"][1]))
    levels = arrivals()
    out = []
    for p, h in zip(prior["passive"], sharp["stations"], strict=True):
        e = p["edge"]
        assert e == h["edge"]
        trial = short_word(g, path, tuple(h["pair"]), h)
        rates = [p["blank"], shifted_blank(p["variance"]), p["live"]]
        hand = Q(str(h["clock"]["rates"][h["count"]]))
        answer = evidence(levels[e], rates, hand)
        assert answer["field_age"] == h["count"]
        assert abs(Q(answer["gain"]) - Q(2, 27)) < ANGLE
        assert abs(Q(str(answer["field"])) - Q(h["signal"]["field"])) < Q(1, 10**10)
        out.append(
            dict(
                edge=e,
                pair=h["pair"],
                owner=h["clock"]["owner"],
                calibration=trial,
                rates=rates,
                **answer,
            )
        )
    return dict(
        release=prior["release"],
        run=prior["run"],
        manifest=prior["manifest"],
        ground_sha256=tr.ray.marker.digest(ground.HERE / "record.json"),
        recurrence_sha256=tr.ray.marker.digest(rec.HERE / "read.py"),
        field_probability_error=str(EPS),
        phase_error=str(ANGLE),
        hand_probability_error=str(HAND),
        horizon=HORIZON,
        stations=out,
    )


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--mounted", type=Path)
    ap.add_argument("--write", action="store_true")
    args = ap.parse_args()
    out = json.dumps(audit(args.mounted), indent=2) + "\n"
    p = HERE / "record.json"
    if args.write:
        p.write_text(out)
    assert p.read_text() == out
    print("Verified the spectator calibration, field ages and hand counts.")
