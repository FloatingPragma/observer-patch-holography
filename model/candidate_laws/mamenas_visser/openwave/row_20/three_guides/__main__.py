from hashlib import sha256
import math
from pathlib import Path

import numpy as np
from scipy.stats import beta

from ...clock_readout import run_cli
from ..comparison_green.instrument import meter, one_contact
from .apparatus import displacement_probability, finite_age_field, green, make_guides


HERE = Path(__file__).resolve().parent
TRIALS = 2**28
ALPHA = .01 / (2*1024)
RADII = ((3, 5, 6), (8, 12, 16), (16, 24, 32))
SEEDS = (520427, 520439)


def bank(rng, p):
    count = int(rng.binomial(TRIALS, p))
    lo = beta.ppf(ALPHA, count, TRIALS-count+1) if count else 0.
    hi = beta.isf(ALPHA, count+1, TRIALS-count) if count < TRIALS else 1.
    return {"yes": count, "total": TRIALS,
            "simultaneous_interval": [max(0., lo-1e-12), min(1., hi+1e-12)]}


def ratio(a, b):
    if b[0] <= 0:
        raise ArithmeticError("unresolved calibration denominator")
    terms = [x/y for x in a for y in b]
    return [min(terms), max(terms)]


def diff(a, b):
    return [a[0]-b[1], a[1]-b[0]]


def calibration(rng, p_blank, p_mark, transitions):
    blank, marked = bank(rng, p_blank), bank(rng, p_mark)
    jumps = [bank(rng, transitions[order+"/retained"]) for order in ("10", "01")]
    d_range = [min(b["simultaneous_interval"][0] for b in jumps)/6,
               max(b["simultaneous_interval"][1] for b in jumps)/6]
    return {"blank": blank, "marked": marked, "movement_by_tag_order": jumps,
            "D_range": d_range}


def read_point(rng, visit, revisit, p0, p1, cal):
    # Strong Markov renewal at the first visit, with every later holding step counted.
    chance, escape = visit/revisit, 1/revisit
    hit = bank(rng, chance)
    esc = bank(rng, escape)
    clock = bank(rng, p0+(p1-p0)*chance)
    dark0, dark1 = (cal[k]["simultaneous_interval"] for k in ("blank", "marked"))
    inferred = ratio(diff(clock["simultaneous_interval"], dark0), diff(dark1, dark0))
    return {"ever_hit": hit, "escape_before_next_visit": esc, "native_clock_dark": clock,
            "direct_visits_interval": ratio(hit["simultaneous_interval"], esc["simultaneous_interval"]),
            "clock_visits_interval": ratio(inferred, esc["simultaneous_interval"])}


def ratios(points, radii, direction, d_range):
    out = []
    for i in (0, 1):
        delta = (1/radii[i]-1/radii[2])/np.linalg.norm(direction)
        row = {}
        for mode in ("clock_visits_interval", "direct_visits_interval"):
            measured = diff(points[i][mode], points[2][mode])
            extrema = [4*math.pi*value*d/delta for value in measured for d in d_range]
            row[mode] = [min(extrema), max(extrema)]
        out.append(row)
    return out


def trajectory_check(rng, guides, n=1024):
    """First hits and escapes from complete independent native guide-walk records."""
    ell = (len(guides[0])-1)//2
    # These trials check an adjacent receiver efficiently even on the widest guide.
    position = np.zeros((n, 3), dtype=int)
    alive = np.ones(n, dtype=bool)
    hit = np.zeros(n, dtype=bool)
    visits = 0
    steps = 0
    while np.any(alive):
        idx = np.flatnonzero(alive)
        axis = rng.integers(3, size=len(idx))
        # Sum the native sign over its two outcomes; the marginal destination
        # law on the paired, unlike stocks is a fair stay or transfer.
        parity = rng.integers(2, size=len(idx))
        moved = rng.integers(2, size=len(idx))
        where = position[idx, axis]
        direction = np.where((where+ell) % 2 == parity, 1, -1)
        position[idx, axis] += moved*direction
        seen = np.all(position[idx] == (1, 0, 0), axis=1)
        hit[idx] |= seen
        visits += int(seen.sum())
        alive[idx] = np.abs(position[idx]).max(axis=1) < ell
        steps += 1
    return {"launches": n, "hit_adjacent": int(hit.sum()), "visits_adjacent": visits,
            "complete_absorptions": n, "longest_clock": steps}


def contact_transcript(guides, level):
    rng = np.random.default_rng(209681+level)
    half = len(guides[0])//2
    pos = [half]*3
    trace = []
    for _ in range(24):
        axis, parity = int(rng.integers(3)), int(rng.integers(2))
        j = pos[axis]
        lower = j if j % 2 == parity else j-1
        edge = tuple(guides[axis][lower:lower+2])
        tags = (int(lower == j), int(lower != j))
        table = one_contact(edge, *tags, "retained")
        sign, word = divmod(int(rng.choice(8, p=table.ravel())), 4)
        pos[axis] = lower if word == 2 else lower+1
        trace.append([axis, parity, *edge, 1-2*sign, word//2, word%2, *pos])
    return trace


def run():
    """Reproduce the held potential drops on measured three-guide and parked-guide contacts."""
    freeze = (HERE/"DESIGN.sha256").read_text().split()[0]
    if sha256((HERE/"DESIGN.md").read_bytes()).hexdigest() != freeze:
        raise ValueError("three-guide design changed")
    d, transitions = displacement_probability()
    idle, loaded = meter((0, 1))
    p0, p1 = max(0., idle[0, 1]), loaded[0, 1]
    rngs = [np.random.default_rng(seed) for seed in SEEDS]
    cals = [calibration(rng, p0, p1, transitions) for rng in rngs]
    panels = []
    for level, radii in enumerate(RADII):
        guides = make_guides(level)
        half = (len(guides[0])-1)//2
        board = {"cells": 20*4**level, "guides": guides, "collector_half_distance": half, "rays": {}}
        for direction in ((1, 0, 0), (1, 1, 0), (1, 1, 1), (1, 0)):
            origin = (0,)*len(direction)
            targets = [tuple(r*x for x in direction) for r in radii]
            forward, age, tail = finite_age_field(half, d, targets)
            visits = [green(half, d, origin, t) for t in targets]
            revisits = [green(half, d, t, t) for t in targets]
            np.testing.assert_allclose(forward, visits, atol=2e-12+tail, rtol=0)
            rows = []
            for rng, cal in zip(rngs, cals, strict=True):
                observed = [read_point(rng, v, a, p0, p1, cal) for v, a in zip(visits, revisits, strict=True)]
                rows.append({"observations": observed,
                             "normalized_drops_to_last": ratios(observed, radii, direction, cal["D_range"])})
            unit = np.linalg.norm(direction)
            expected = [4*math.pi*d*(visits[i]-visits[2])*unit/(1/radii[i]-1/radii[2]) for i in (0, 1)]
            board["rays"]["".join(map(str, direction))] = {
                "coordinates": targets, "expected_visits": visits, "receiver_started_visits": revisits,
                "independent_forward_visits": forward, "finite_age": age,
                "tail_upper": math.ceil(tail*1e12)/1e12,
                "exact_lattice_to_continuum_drop_ratio": expected, "simulated_labs": rows}
        board["trajectories"] = trajectory_check(np.random.default_rng(251052+level), guides)
        board["representative_offers_and_committed_sign_destinations"] = contact_transcript(guides, level)
        panels.append(board)
    return {"design_sha256": freeze, "source": "One central injection on three retained position records",
            "per_oriented_step_probability": d, "native_tag_returns": transitions,
            "ramsey_gains_blank_marked": [p0, p1], "seeds": SEEDS, "calibration": cals, "boards": panels}


if __name__ == "__main__":
    run_cli(__file__, run)
