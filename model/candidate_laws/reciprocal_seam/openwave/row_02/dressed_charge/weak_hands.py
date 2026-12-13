"""One lower, two measured material residences and a clock-dependent transfer control."""

import cmath
from fractions import Fraction as F
from functools import cache
from hashlib import sha256
import json
from math import pi, sin, sqrt

import numpy as np

from ..coherent_reference.measure import N, Q, L, U, V, swap_term
from ..enclosure.transport.transfer import measure as transfer
from . import weak_coast as c
from . import weak_duration as d

SEED = 1553777122
RING = "eb095a9aa5b7ac23344fcece0633300be0ec6217bf554da95d2b678c117dddc5"
DELIVERY = "5a718a0d22457a811673af870a540fb4e267ed0b464e4d7feafad8099a05f295"
# Receiver and donor round trips in the interval, free records in the interval.
SETTINGS = dict(idle=(0, 0, 1), receiver=(1, 0, 1), donor=(0, 2, 9),
                both=(1, 1, 1), recurrence=(21, 0, 1))
t = transfer.t


@cache
def source():
    def checked(path, expected):
        data = path.read_text(encoding="utf-8").encode()
        if sha256(data).hexdigest() != expected:
            raise ValueError(f"Check transfer input {path}")
        return json.loads(data)

    ring, booking = checked(t.OUT, RING), checked(transfer.OUT, DELIVERY)
    if (ring["sites"] != booking["sites"] or booking["sites"] != t.SITES
            or ring["indices"] != t.INDICES
            or ring["manifest_sha256"] != booking["manifest_sha256"]
            or (booking["release"], booking["run"], booking["manifest_sha256"]) !=
            (t.native.RELEASE, t.native.RUN, t.native.MANIFEST)
            or t.EDGES != [(i, (i+1) % 6) for i in range(6)]+[(i, i+6) for i in range(6)]):
        raise ValueError("Check enrolled ring and spokes")
    return booking["cases"]["024"]


def program(name, early):
    r, a, n = SETTINGS[name]
    turn = source()["paths"]["return"]["program"]
    middle = [8, 8]*r+[6, 6]*a+[-1]*n
    finish = [6, 6]*max(r-a, 0)+[8, 8]*max(a-r, 0)
    return (turn+middle if early else middle+turn)+finish


def path(name, fill, early):
    data = source()
    labels = data[{V: "vacancy_control", U: "stocks"}[fill]].copy()
    e, b = tuple(map(F, data["initial"])), [F(0)]
    hands = [0]*12
    active, skew = [0, 0], [[0, 0] for _ in range(12)]
    currents, impulses = [], {}
    peak = t.cost(e, b[0])
    age = 1  # Common opening free step on the stationary preparation.
    if labels[:6] != [L]+[fill]*5 or t.tags(e) != tuple(Q[i] for i in labels):
        raise ValueError("Check initial stock and stationary charges")
    for j in program(name, early):
        if j == -1:
            e, b = transfer.CHART.step(e, b)
            age += 1
        else:
            x, y = t.EDGES[j]
            i, k = labels[x], labels[y]
            term = swap_term(i, k)
            if term.amplitude != 1 or term.flux != Q[k]-Q[i]:
                raise ValueError("Check full exchange")
            hands[x] += 1
            hands[y] += 1
            for index, stock in enumerate((N, Q)):
                active[index] += stock[i]+stock[k]
                delta = stock[term.left]-stock[i]
                skew[j][index] += (hands[x]-hands[y])*delta
            currents.append([age, j, N[i], N[k], Q[i], Q[k], term.flux, -term.flux])
            labels[x], labels[y] = term.left, term.right
            impulses.setdefault(age, [0]*12)[j] += term.flux
            e = tuple(v+term.flux*(m == j) for m, v in enumerate(e))
        if t.tags(e) != tuple(Q[i] for i in labels):
            raise ArithmeticError("Unbalanced charge record")
        peak = max(peak, t.cost(e, b[0]))
    if (labels.index(L) != 2 or e != transfer.stationary(2, (0, 2, 4))
            or b != [0] or t.cost(e, b[0]) != F(data["opening"])):
        raise ArithmeticError("No stationary return")
    record = dict(currents=currents, records=age, hands=hands, final=labels,
                  active=active, skew=skew, peak=str(peak))
    return record, [(tuple(v), a) for a, v in impulses.items() if any(v)]


@cache
def comparison(name, fill):
    early, first = path(name, fill, True)
    late, second = path(name, fill, False)
    initial = tuple(map(F, source()["initial"]))
    # Equal-time translations have zero mutual commutator.
    phase = t.phase.phase_kappa(transfer.CHART, initial, second, first)
    visibility = transfer.GROUND.visibility(transfer.CHART, second, first, 18)
    if phase or visibility != 1 or any(early[k] != late[k] for k in ("records", "hands", "final")):
        raise ArithmeticError("Unmatched field, clock or final stocks")
    return dict(early=early, late=late, field_phase=str(phase/18), visibility=visibility)


def phase(pair, price=(0., 0.), fee=(0., 0.), edge=None):
    """Early relative to late. Both rate pairs use radians per unit exposure."""
    first, last = pair["early"], pair["late"]
    angle = 0.
    for k in range(2):
        angle -= price[k]*(first["active"][k]-last["active"][k])
        for j in range(12):
            if edge is None or j == edge:
                angle -= fee[k]*(first["skew"][j][k]-last["skew"][j][k])
    return angle*pi


def clocks(rng, arm):
    """Matched endpoint copies read the port-zero hand at every used exposure."""
    banks = {}
    for i, count in enumerate(comparison("recurrence", V)[arm]["hands"]):
        if not count:
            continue
        pulse = d.hand(rng, 1)
        marks = [d.hand(rng, 6*j) for j in range(count+1)]
        idle = marks[0]
        one = pulse["angle"]-idle["angle"]
        uncertainty = pulse["error"]+idle["error"]
        if not uncertainty < one < pi-uncertainty:
            raise ArithmeticError("Unresolved positive pulse")
        for j, mark in enumerate(marks):
            raw = mark["angle"]-idle["angle"]
            error = mark["error"]+idle["error"]
            reference = 6*j*one
            value = raw+2*pi*round((reference-raw)/(2*pi))
            if abs(value-reference)+error+6*j*uncertainty >= pi:
                raise ArithmeticError("Clock winding ambiguous")
            mark["time"] = c.interval(value/d.GAP, error/d.GAP)
        banks[i] = dict(pulse=pulse, marks=marks)
    return banks


def reunion(banks, name):
    """The two independent arm calibrations must include a common end reading."""
    stations = []
    for arm, bank in banks.items():
        counts = comparison(name, V)[arm]["hands"]
        stations.extend(bank[i]["marks"][counts[i]]["time"] for i in (0, 2))
    result = [max(x[0] for x in stations), min(x[1] for x in stations)]
    if result[0] > result[1]:
        raise ArithmeticError("Donor and receiver hands disagree on return")
    return result


def elapsed(banks, site, rounds):
    """Require the same added duration before or after delivery and on the leaf."""
    spans = []
    for arm, bank in banks.items():
        for i, start in ((site, 5 if arm == "early" else 0), (site+6, 0)):
            marks = bank[i]["marks"]
            spans.append(c.combine((1, marks[start+2*rounds]["time"]), (-1, marks[start]["time"])))
    span = [max(x[0] for x in spans), min(x[1] for x in spans)]
    if not 0 < span[0] <= span[1]:
        raise ArithmeticError("Round-trip hands disagree")
    return span


def exits(rng, angle, marked=False):
    x, y = t.phase.reading(float(not marked), angle)
    clicks = [int(rng.binomial(d.TRIALS, p)) for p in (x, y)]
    z = 2*complex(clicks[0], -clicks[1])/d.TRIALS-complex(1, -1)
    radius = 2*sqrt(2)*d.RADIUS
    return dict(clicks=clicks, real=z.real, imag=z.imag, radius=radius)


def contrast(out, idle):
    a, e = d.quadrant(complex(out["real"], out["imag"]), out["radius"])
    b, f = d.quadrant(complex(idle["real"], idle["imag"]), idle["radius"])
    angle = cmath.phase(cmath.exp(1j*(a-b)))
    if abs(angle)+e+f >= pi:
        raise ValueError("Unresolved relative phase")
    return c.interval(angle, e+f)


def survey(rng, banks, **settings):
    records, readings = {}, {}
    for fill in (V, U):
        arm = {name: exits(rng, phase(comparison(name, fill), **settings)) for name in SETTINGS}
        records[fill] = arm
        readings[fill] = {k: contrast(v, arm["idle"]) for k, v in arm.items() if k != "idle"}
    dt = elapsed(banks, 2, 1)
    v, u = (c.ratio(readings[k]["receiver"], dt) for k in (V, U))
    load = c.combine((1, u), (-1, v))
    charge = c.combine((1/3, u))
    held = {}
    for fill, slope in ((V, v), (U, u)):
        held[fill] = {}
        for name in ("donor", "both", "recurrence"):
            r, a, _ = SETTINGS[name]
            duration = c.combine((1, elapsed(banks, 2, r) if r else [0, 0]),
                                 (-1, elapsed(banks, 0, a) if a else [0, 0]))
            prediction = c.product(duration, slope)
            center = sum(prediction)/2
            wind = 2*pi*round(center/(2*pi))
            if max(abs(x-wind) for x in prediction) >= pi:
                raise ValueError("Prediction crosses the angle cut")
            held[fill][name] = [x-wind for x in prediction]
    # A second inverse uses the donor after testing the receiver-only prediction.
    # The difference removes any shared material rates.
    opposite = {i: c.ratio(c.combine((-1, readings[i]["donor"])), elapsed(banks, 0, 2))
                for i in (V, U)}
    difference = dict(load=c.combine((1, load), (-1, opposite[U]), (1, opposite[V])),
                      charge=c.combine((1, charge), (-1/3, opposite[U])))
    balanced = {i: c.combine((1, readings[i]["receiver"]),
                             (-1, c.product(elapsed(banks, 0, 1), opposite[i]))) for i in (V, U)}
    return dict(records=records, phases=readings, load=load, charge=charge, held=held,
                difference=difference, balanced=balanced)


def hand_limit(banks):
    """Distinguishability if only the two advancing hands inform the late transfer."""
    arc = 0.
    for site in (2, 8):
        marks = banks["late"][site]["marks"]
        angle = cmath.phase(cmath.exp(1j*(marks[42]["angle"]-marks[0]["angle"])))
        arc += abs(angle)+marks[42]["error"]+marks[0]["error"]
    return sin(min(pi, arc)/2)


def run():
    rng = np.random.default_rng(SEED)
    banks = {arm: clocks(rng, arm) for arm in ("early", "late")}
    active = (1/8, 1/72)
    mimic = tuple(-x for x in active)
    return dict(release=t.native.RELEASE, run=t.native.RUN, manifest_sha256=t.native.MANIFEST,
                ring_sha256=RING, transfer_sha256=DELIVERY,
                seed=SEED, trials=d.TRIALS, hands=banks, hand_limit=hand_limit(banks),
                reunion={k: reunion(banks, k) for k in SETTINGS},
                sites=t.SITES, paths={k: {i: comparison(k, i) for i in (V, U)} for k in SETTINGS},
                native=survey(rng, banks), active=survey(rng, banks, price=active),
                receiver_fee=survey(rng, banks, fee=mimic, edge=1),
                all_fees=survey(rng, banks, fee=mimic),
                marked=exits(rng, phase(comparison("receiver", V), price=active), True))


if __name__ == "__main__":
    print(json.dumps(run(), allow_nan=False, indent=2))
