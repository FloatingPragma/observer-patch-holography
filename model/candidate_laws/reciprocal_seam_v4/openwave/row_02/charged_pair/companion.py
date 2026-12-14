"""Follow the parked upper from the repair. Read its sign and the charge recoil."""

from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

import numpy as np

from . import companion_clock, neutral_seats as seats, source_push as push
from .meter import bounds, iv, probability

m = push.m
REF = 8  # Additional neutral seat at 1948, outside the released guide.
STOPS = (3, 6, 8, 25, 27)


def bank(count):
    words = [(i, u) for i in range(8)
             for u in combinations([j for j in range(9) if i != j], count)]
    return {word: j for j, word in enumerate(words)}


def exchange(index, a, b):
    """The terminal transposition includes its unique electric write on this tree."""
    def flip(j):
        return a+b-j if j in (a, b) else j

    # The reference sign is asked only with two neutral ends. Skip all other words.
    return np.array([index[i, u] if flip(i) == REF else
                     index[flip(i), tuple(sorted(map(flip, u)))] for i, u in index])


def source(index, spread):
    """Add the local odd pair to six vacancies or to three even pairs in alternation."""
    x = np.zeros((len(index), 2))
    cells = range(4 if spread else 1)
    for (i, u), j in index.items():
        cell = i//2
        if cell not in cells or ((i ^ 1) in u) == (REF in u):
            continue
        sign = 1 if REF in u else -1
        if len(u) == 1:
            x[j, i % 2] = sign
        else:
            counts = [sum(k//2 == a for k in u) for a in range(4) if a != cell]
            a, b, c = counts
            # The six permutations each include one normalized even mixed pair.
            x[j, i % 2] = sign*(b-a)*(c-a)*(c-b)/2
    return x/np.linalg.norm(x, axis=0)


def apparatus(row, index, neutral=True):
    """Carry both randomized launch columns, all electric prices and both matchings."""
    f = row["field"]
    _, layer = m.flight(f, -3-f, [list(range(0, 15, 2))])
    a, idle = [layer(0, k)[1:3, 1:3] for k in (1, 0)]
    read = seats.send_line.controller(a, idle, row["waits"])[:, row["lower_start"]]
    # Purify the actual finite mixture. No delay record enters the detector.
    weights, vectors = np.linalg.eigh(seats.launch(row))
    assert min(weights) > -1e-13
    start = vectors*np.sqrt(np.maximum(weights, 0))
    fields = m.preparation(f, -3-f)[1]
    prices = np.array([sum(e*e for e in fields[1+i]) for i, _ in index])
    wait = np.exp(-1j*prices[:, None]/m.PHASE_DENOMINATOR)
    turns = [seats.turn(f, j, neutral, index) for j in range(7)]

    def visit(v, parity):
        v = wait*v
        for dest, stay, hop in turns[parity::2]:
            v = stay*v+(hop*v)[dest]
        return v

    return start, read, visit


def prob(v):
    return float(np.vdot(v, v).real)


def receive(index, v, reader, mark=False):
    """Correct lower line at the far cell, or no lower there. Include both losses."""
    lower = np.array([i for i, _ in index])
    if mark:
        ref = np.array([REF in u for _, u in index])
        v = np.hstack((v*ref[:, None], v*~ref[:, None]))
    far = exchange(index, 6, 7)
    hit = (reader[0]*v+reader[1]*v[far])*(lower == 6)[:, None]
    absent = v*(lower < 6)[:, None]
    flip = exchange(index, 7, REF)
    return [prob(hit), prob(hit-hit[flip])/4, prob(absent), prob(absent-absent[flip])/4]


def price(index, v, visit):
    """Record the outer fraction and all incident odd rates on fresh copies."""
    outer = np.array([i % 2 == 1 for i, _ in index])
    records = []
    for p in (0, 1):
        odds = [prob(v-v[exchange(index, j, j+1)])/4 for j in range(p, 7, 2)]
        records.append([prob(v[outer]), *odds])
        v = visit(v, p)
    return [np.round(group, 11).tolist() for group in records]


def recoil(index, cell, visit, f):
    """Distribute the whole two-holder input before the original electric pulses."""
    v = source(index, True) @ cell
    prices = push.action(f)
    phases = np.column_stack([push.pulse(prices, n*sign)
                              for n in push.PULSES for sign in (1, -1)])
    lower = np.array([i for i, _ in index])
    v = (v[:, :, None]*phases[lower, None, :]).reshape(len(index), -1)
    records = []
    for _ in range(2):
        v = visit(visit(v, 0), 1)
        p = (abs(v[lower >= 4])**2).reshape(-1, phases.shape[1]).sum(axis=0)
        records.append(np.round(p, 11).tolist())
    return records


def slopes(records, angle):
    """Infer both odd slopes with three signed pulses. Check the fourth."""
    if len(records) != 2 or any(len(row) != 8 for row in records):
        raise ValueError("Incomplete recoil reports")
    first, last = [[2*(probability(a)-probability(b)) for a, b in zip(
        row[::2], row[1::2], strict=True)] for row in records]
    k = iv.mpf(angle)
    if not (.6 < k.a and k.b < .7):
        raise ValueError("Unresolved impulse")
    nodes = [iv.cos(n*k) for n in push.PULSES]
    sines = [iv.sin(n*k) for n in push.PULSES]
    a = first[0]/sines[0]
    b = [(y-x)/s for x, y, s in zip(first, last, sines, strict=True)]
    prediction = push.fit(nodes[:3], b[:3], nodes[3])
    if any(abs(x-a*s).a > 0 for x, s in zip(first, sines, strict=True)):
        raise ValueError("Missed first response")
    if abs(b[3]-prediction).a > 0:
        raise ValueError("Missed second response")
    return [bounds(a), bounds(push.fit(nodes[:3], b[:3], 1))]


def experiment(row, count, angle):
    index = bank(count)
    start, reader, visit = apparatus(row, index)
    v = source(index, False) @ start
    h = []
    for stop in range(1, max(STOPS)+1):
        v = visit(visit(v, 0), 1)
        if stop in STOPS:
            h.append(receive(index, v, reader))
        if stop == 25:
            duration = price(index, v, visit)
            marked = receive(index, v, reader, True)
    currents = recoil(index, start, visit, row["field"])
    _, _, parked = apparatus(row, index, False)
    v = source(index, False) @ start
    for _ in range(25):
        v = parked(parked(v, 0), 1)
    return dict(uppers=count, records=np.round(h, 11).tolist(), incident_25=duration,
                marked_25=np.round(marked, 11).tolist(),
                parked_25=np.round(receive(index, v, reader), 11).tolist(),
                right=currents, slopes=slopes(currents, angle))


def read(mounted=False):
    def load(module):
        return Path(module.__file__).with_suffix(".json").read_bytes().replace(b"\r\n", b"\n")

    data = load(seats.send_line)
    calibration = load(push)
    source_data = json.loads(data)
    impulses = json.loads(calibration)
    assert source_data["charge_sha256"] == sha256(calibration).hexdigest()
    assert impulses["manifest_sha256"] == m.step.PIN and impulses["archive_sha256"] == m.step.DIGEST
    assert impulses["visits"] == m.visits(m.waves.wiring(mounted))
    panels = []
    for row, pulse in zip(source_data["panels"], impulses["panels"], strict=True):
        assert row["field"] == pulse["field"]
        angle = push.estimate(pulse["blank"], pulse["readings"])["push"]
        rates = companion_clock.clock(row["field"], pulse["strict"]["final"])
        panels.append(dict(field=row["field"], impulse=angle,
                           clock=rates, shift=companion_clock.shift(rates),
                           trials=[experiment(row, n, angle) for n in (1, 4)]))
    changed = companion_clock.clock(panels[0]["field"], impulses["panels"][0]["strict"]["final"],
                                    extra=.00025)
    return dict(manifest_sha256=m.step.PIN, launch_sha256=sha256(data).hexdigest(),
                reference=m.DONOR, receiver=list(m.PATH[-2:]), stops=list(STOPS),
                holds=list(companion_clock.OFFSETS), extra=.00025,
                changed=changed, changed_shift=companion_clock.shift(changed),
                panels=panels, electron_rest_energy=None)


if __name__ == "__main__":
    m.cli(read, __file__)
