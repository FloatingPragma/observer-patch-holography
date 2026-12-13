"""Separate the time-averaged magnetic energy of a circulating negative from work."""

import argparse
from functools import cache
from hashlib import sha256
import json
from math import log, sqrt
from pathlib import Path
import subprocess

import numpy as np
import sympy as sp

from . import weak_scale as f

c = f.u.c
g = c.p.g
H = 1553752688
RING = (H, 1553752664, 1553752996, 1553753016, 1553752968, 1553752644)
LARGE = (H, 1553752664, 1553752667, 1553752665, 1553752998, 1553752999, *RING[2:])
TAPS = ((1553752968, 1553752644), (1553752998, 1553752999), (1553752691, 1553752689))
SEED = 79044661258142
TRIALS = 2**59
STEP = sp.Rational(1, 3)


@cache
def opening():
    sites, _, d, _, _ = g.graph()
    q = g.opening(False)+d*g.write(c.t.ROUTE)
    # The midpoint in weak_scale. The four cut readings are 1,1,1,0.
    for i in (0, 1, 2, 4, 5):
        a, b = c.CUTS[i]
        q[sites.index(a)] += 3
        q[sites.index(b)] -= 3
    return sp.ImmutableMatrix(q)


def plan(route=RING, dwell=1, mode="single", burst=False):
    """Prepare a separate lane for a second stock if needed. All lanes start at H."""
    sites, edges, d, faces, lift = g.graph()
    q = sp.Matrix(opening())
    second = {"double": (6, 1553752968), "neutral": (4, c.t.R),
              "together": (5, 1553752998), "opposite": (5, 1553752998)}
    if mode in second:
        label, donor = second[mode]
        delta = 0 if label == 4 else 3
        q[sites.index(donor)] += delta
        q[sites.index(H)] -= delta
    elif mode not in ("single", "reverse"):
        raise ValueError("Check mobile stock")
    start = lift*q[:-1, :]
    if d*start != q or not (faces.T*start).is_zero_matrix:
        raise ArithmeticError("Opening field not stationary")
    lanes = [] if mode in ("double", "neutral") else [(5, -1 if mode == "reverse" else 1)]
    if mode in second:
        lanes.append((label, -1 if mode == "opposite" else 1))
    period = len(route)*dwell
    moves = [[] for _ in range(period)]
    for j in range(len(route)):
        for lane, (_, direction) in enumerate(lanes):
            a, b = (route[direction*k % len(route)] for k in (j, j+1))
            moves[0 if burst else j*dwell].append((lane, a, b))
    return dict(initial=list(map(str, start)), labels=[k for k, _ in lanes],
                moves=moves, length=len(route), sites=sites, edges=edges)


def filter_weights(period):
    """Positive average over a period, cancelling both free oscillations exactly."""
    coeff = [sp.Integer(1)]
    for lam in (4, 7):
        a = 2-STEP**2*lam
        coeff = np.convolve(coeff, [1, 0, 0, 3*a-a**3, 0, 0, 1]).tolist()
    w = np.convolve(coeff, [1]*period).tolist()
    if min(w) <= 0:
        raise ArithmeticError("Not a positive average")
    return [v/sum(w) for v in w]


def price(e, b, faces):
    return (e.dot(e)+b.dot(b)-STEP*b.dot(faces.T*e))/36


@cache
def taps():
    _, edges, _, faces, _ = g.graph()
    ids = [edges.index(tuple(sorted(edge))) for edge in TAPS]
    if faces[ids, :] != sp.diag(-1, 1, -1):
        raise ArithmeticError("Check oriented magnetic probes")
    return ids


def trace(settings):
    """An independent rational replay. Return signed probe records and controller work."""
    _, edges, _, faces, _ = g.graph()
    e = sp.Matrix([sp.Rational(x) for x in settings["initial"]])
    b = sp.zeros(3, 1)
    weights = filter_weights(len(settings["moves"]))
    rows, fields, costs = [], [], []
    for step in range(len(weights)):
        prior = price(e, b, faces)
        for lane, x, y in settings["moves"][step % len(settings["moves"])]:
            k = edges.index(tuple(sorted((x, y))))
            stock = settings["labels"][lane]
            term = c.p.swap_term(stock, 0)
            e[k] += int(term.flux)*(1 if x < y else -1)
        before = e.copy()
        b = b-STEP*faces.T*e
        e = e+STEP*faces*b
        rows.append([[str(s[k] if a < b else -s[k]) for k, (a, b) in zip(taps(), TAPS, strict=True)]
                     for s in (before, e)])
        fields.append((before, b))
        costs.append(price(e, b, faces)-prior)
    return rows, fields, costs


def decode(values, period):
    """Only before/after electric means at the three private edges enter this inverse."""
    w = np.asarray(filter_weights(period), float)
    diff = np.diff(np.asarray(values, float), axis=1)[:, 0]
    return (w@diff)/float(STEP)


def sample(rng, rows, period, mid):
    # Every private edge has weights 1/3 and 2/3 on the two frequency spaces.
    omega = [sqrt(lam*(1-lam/36)) for lam in (4, 7)]
    variance = 3/omega[0]+6/omega[1]
    means = np.vectorize(lambda s: float(sp.Rational(s)))(rows)
    n = rng.binomial(TRIALS, mid, size=means.shape)
    error = np.sqrt(variance/n)
    obs = rng.normal(means, error)
    b = decode(obs, period)
    weights = np.array(filter_weights(period), float)
    sigma = np.sqrt(((error*weights[:, None, None])**2).sum(axis=(0, 1)))/float(STEP)
    rad = sqrt(2*log(8192/.01))*sigma+1e-10
    lo, hi = np.maximum(abs(b)-rad, 0.), abs(b)+rad
    energy = [float(lo@lo/36), float(hi@hi/36)]
    return dict(counts=n.tolist(), means=obs.tolist(), magnetic=np.column_stack((b-rad, b+rad)).tolist(),
                energy=energy)


def instruments():
    return dict(single=plan(), slow=plan(dwell=2), burst=plan(dwell=2, burst=True),
                reverse=plan(mode="reverse"), large=plan(LARGE), opposite=plan(mode="opposite"),
                together=plan(mode="together"), double=plan(mode="double"),
                neutral=plan(mode="neutral"))


def replay(root, programs):
    script = Path(__file__).with_suffix(".mjs")
    data = json.loads((g.light.light.HERE/"light.json").read_bytes())["aperture"]
    payload = dict(plans=programs, faces=data["faces"], taps=TAPS, extra=12)
    out = subprocess.check_output(["node", str(script), str(root)], input=json.dumps(payload).encode())
    return json.loads(out)


def summarize(settings, mid, rng, collider=None):
    rows, fields, costs = trace(settings)
    if collider is not None and collider != rows:
        raise ArithmeticError("Collider and rational replay disagree")
    period = len(settings["moves"])
    w = filter_weights(period)
    e = sum((x*a for x, (a, _) in zip(w, fields, strict=True)), sp.zeros(15, 1))
    b = sum((x*a for x, (_, a) in zip(w, fields, strict=True)), sp.zeros(3, 1))
    faces = g.graph()[3]
    if not (faces.T*e).is_zero_matrix:
        raise ArithmeticError("Unresolved circulation")
    mean = sum(x*price(a, y+STEP*faces.T*a, faces)
               for x, (a, y) in zip(w, fields, strict=True))
    spread = mean-price(e, b, faces)
    signed = sample(rng, rows, period, mid)
    speed = settings["length"]/(STEP*period)
    return dict(period=period, speed=float(speed), field=list(map(str, b)),
                trace_sha256=sha256(json.dumps(rows, separators=(",", ":")).encode()).hexdigest(),
                first_cycle_work=str(sum(costs[:period])), spread=str(spread),
                mean_electric=str(e.dot(e)/36), mean_magnetic=str(b.dot(b)/36),
                coefficient=[float(2*v/speed**2) for v in signed["energy"]], **signed)


def run(root=None):
    x, b, spin = f.release()
    mid = float(np.linalg.norm(x)**2)
    y = b@x
    chance = float(np.linalg.norm(y)**2)
    a = y.ravel()
    probs = f.m.distribution(np.outer(a, a.conj())/chance, spin,
                             ((2, 7, 2), (-4, 3, -6)), ((5, -8, -3), (-1, 1, -10)))
    rng = np.random.default_rng(SEED)
    programs = instruments()
    collider = replay(root, programs) if root else {}
    if root and set(collider) != set(programs):
        raise ArithmeticError("Incomplete Collider replay")
    output = {}
    for key, settings in programs.items():
        row = summarize(settings, mid, rng, collider.get(key))
        selected = int(rng.binomial(TRIALS, mid))
        success = int(rng.binomial(selected, chance/mid))
        row["spin"] = dict(refused=TRIALS-selected, missed=selected-success,
                           **f.m.bank(rng, success, probs))
        output[key] = row
    return dict(seed=SEED, trials=TRIALS, mid=mid, arrival=chance, readings=output)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--collider", type=Path)
    print(json.dumps(run(parser.parse_args().collider), allow_nan=False, indent=2))
