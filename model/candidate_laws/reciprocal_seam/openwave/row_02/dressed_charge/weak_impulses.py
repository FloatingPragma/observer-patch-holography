"""An equal impulse test using only measured energy differences."""

from functools import lru_cache
from hashlib import sha256
import json
from math import asin, atan2, cos, factorial, log, pi, sin, sqrt

import numpy as np

from . import weak_sector as sector

INPUT = sector.HERE/"weak_sector.json"
SIZE = 48
TURN = 2*pi/SIZE
WAITS = (8, 128, 2048, 32768)
SEED = 79044661258204
SPILL = .0025
RADIUS = 2e-5


def counter(k):
    hand = np.exp(1j*TURN*k*np.arange(SIZE))/sqrt(SIZE)
    # The two returned paths move the lower by +2 and -2. The hand
    # follows every exchange on both paths, including the reversed four.
    def path(direction):
        pointer = hand
        for hops in (3, -4, 3):
            pointer = np.roll(pointer, direction*hops)
        return pointer

    return np.vdot(path(1), path(-1))


@lru_cache(maxsize=1)
def outgoing():
    """Column bounds on the displacement omitted above the oscillator cut."""
    n = sector.DEGREE+1

    def raise_by(i, j):
        return sector.Z**(j-i)*sqrt(factorial(j)/factorial(i))/factorial(j-i)

    def tail(k):
        return min(1., sum(raise_by(i, k)*raise_by(i, n)
                           /(1-sector.Z*sqrt(n+1)/(n+1-i)) for i in range(k+1)))

    return np.tile([tail(k) for k in range(n)], 2)


def dwell(arm, k):
    # The identical input is used for every kick. No filter after the push.
    h, _, _ = sector.matrices(arm["gain"], arm["p"]+k*TURN)
    levels, u = np.linalg.eigh(h)
    weights = u.conj().T@arm["vector"]
    leakage = arm["gain"]*(outgoing()@(abs(u)@abs(weights)))
    if leakage >= 1e-10:
        raise ArithmeticError("Increase oscillator cutoff")
    return [u@(weights*np.exp(-1j*t*levels)) for t in WAITS]


def bank(rng, arm, kicks):
    if arm["gap"] < (.95 if arm["p"] else 1.90)*arm["gain"]:
        raise ArithmeticError("Unresolved launch gap")
    # Keep both signs of one and two tally steps at rest. No new
    # preparation or reorientation when the charge is travelling.
    reference = dwell(arm, 0)
    out = {}
    for k in kicks:
        kicked = dwell(arm, k)
        out[str(k)] = [sector.quadratures(rng, arm["success"], np.vdot(a, b))
                       for a, b in zip(reference, kicked, strict=True)]
    return out


def acquire():
    rng = np.random.default_rng(SEED)
    settings = (-2, -1, 1, 2)
    result = dict(source=sector.source(), input=sha256(INPUT.read_bytes()).hexdigest(),
                  seed=SEED, trials=sector.ATTEMPTS, waits=list(WAITS),
                  counter={str(k): sector.quadratures(rng, 1., counter(k)) for k in settings})
    for key, g in (("unit", 1.), ("half", .5)):
        result[key] = dict(
            rest=bank(rng, sector.prepare(g, 0.), settings),
            moving=[bank(rng, sector.prepare(g, p), (-1, 1))
                    for p in (sector.PITCH, -sector.PITCH)])
    return result


def power(rows):
    # Bound |<T>| from the two measured signs alone.
    def magnitude(row):
        lo, hi = sector.decode(row)
        return max(0., lo, -hi)

    return sum(magnitude(row)**2 for row in rows)


def signed(row, extra):
    # Reuse the trial accounting with a union allowance for this larger bank.
    a, b = sector.decode(row, extra)
    n = sum(row[1:])
    pad = (sqrt(2*log(1024/.01))-sqrt(2*log(256/.01)))/sqrt(n)
    return a-pad, b+pad


def read(pairs, k, moving):
    if (k not in (-2, -1, 1, 2) or (moving and abs(k) != 1)
            or len(pairs) != len(WAITS)):
        raise ValueError("Wrong push or incomplete clock")
    # In one exposure ||H_k-H|| <= g |k| TURN. Both gains are at most one.
    a, b = -abs(k)*TURN, abs(k)*TURN
    for t, pair in zip(WAITS, pairs, strict=True):
        x, y = [signed(row, RADIUS) for row in pair]
        centre = complex(sum(x)/2, sum(y)/2)
        disk = np.hypot(x[1]-x[0], y[1]-y[0])/2
        if abs(centre)+disk < 1-2*SPILL or abs(centre)-disk > 1 or abs(centre) <= disk:
            raise ValueError("Launch failed the contrast test")
        err = asin(disk/abs(centre))+asin(SPILL/(1-SPILL))
        angle = -atan2(centre.imag, centre.real)
        j = round(((a+b)*t/2-angle)/(2*pi))
        if (b-a)*t+2*err >= 2*pi:
            raise ValueError("More than one turn possible")
        a = max(a, (angle+2*pi*j-err)/t)
        b = min(b, (angle+2*pi*j+err)/t)
        if a >= b:
            raise ValueError("Incompatible clock readings")
    return [a, b]


def common(intervals):
    a = max(r[0] for r in intervals)
    b = min(r[1] for r in intervals)
    if a <= 0 or a >= b:
        raise ValueError("Unresolved common gain")
    return [a, b]


def opposite(kick, motion, faster, slower):
    """No repeated kick, chosen angular direction or speed reading here."""
    a, b = kick
    e, f = motion
    l, u = faster
    x, y = [-t for t in reversed(slower)]
    s, t = l-y, u-x
    if not (0 < a <= b < e <= f and 0 < x <= y < l <= u
            and 0 < s <= t < 2*a and y < e):
        raise ValueError("Unresolved positive branches")
    lo = (e*s+(l*l+x*x)/2-b*b)/(2*b-s)
    hi = (f*t+(u*u+y*y)/2-a*a)/(2*a-t)
    if lo <= 0:
        raise ValueError("No resolved positive candidate")
    # For fixed gains each ratio (2R+2K+s)/(2R+K) or (2R+2K+s)/(2R+k)
    # decreases with R. Use the same endpoint in both factors.
    lower = ((l+x)*(2*(hi+e)+s))**2/(16*f*(2*hi+f)*b*(2*hi+b))
    upper = ((u+y)*(2*(lo+f)+t))**2/(16*e*(2*lo+e)*a*(2*lo+a))
    return dict(opposite=[lo, hi], squared_cosine=[lower, upper])


def compare(kick, double, motion, faster, slower):
    a, b = kick
    c, d = double
    if not 0 < 2*b < c <= d < 4*a:
        raise ValueError("Unresolved doubling")
    first = (c*c-4*b*b)/(2*(4*b-c))
    last = (d*d-4*a*a)/(2*(4*a-d))
    return dict(repeat=[first, last], **opposite(kick, motion, faster, slower))


def response(clock, rest, moving, kinetic):
    """Second test on unpushed lines. No transfer or impulse value enters."""
    g0, g1 = [np.arccos(x) for x in reversed(sector.decode(clock, 0.))]
    t0 = sector.decode(rest["step"][0])[1]
    t1 = sector.decode(moving["step"][0])[1]
    lo, hi = sector.decode(moving["step"][1])
    v = g0*max(0., lo, -hi)
    prediction = kinetic[1]*g1*(56*t0/75+65*t1/48)
    if min(v, prediction, t0, t1) <= 0:
        raise ValueError("Unresolved speed or response")
    return dict(speed_floor=v, free_ceiling=sqrt(prediction),
                squared_ratio_floor=v*v/prediction)


def infer(records, original):
    if (records["input"] != sha256(INPUT.read_bytes()).hexdigest()
            or records["source"] != original["source"] or records["source"] != sector.source()
            or records["waits"] != list(WAITS) or records["trials"] != sector.ATTEMPTS
            or original["trials"] != sector.ATTEMPTS):
        raise ValueError("Check clock, source and previous calibration")
    for k in (-2, -1, 1, 2):
        for row, expected in zip(records["counter"][str(k)],
                                 (cos(4*k*TURN), sin(4*k*TURN)), strict=True):
            a, b = signed(row, 0.)
            if not a <= expected <= b:
                raise ValueError("Counter failed returned transfer")
    results = {}
    for key in ("unit", "half"):
        panel = records[key]
        old = original[key]["records"]
        if (len(panel["moving"]) != 2 or sector.label(old["rest"]) != 0
                or power(old["rest"]["step"]) < .97**2):
            raise ValueError("Check reference")
        single, double = [common([read(panel["rest"][str(k)], k, False)
                                  for k in (-i, i)]) for i in (1, 2)]
        rows = []
        for new, launch in zip(panel["moving"], old["moving"], strict=True):
            sign = sector.label(launch)
            if sign == 0 or power(launch["step"]) < .97**2:
                raise ValueError("Unresolved traveller")
            faster = read(new[str(sign)], sign, True)
            slower = read(new[str(-sign)], -sign, True)
            motion = common(sector.energy(launch["fringes"]))
            check = response(old["clock"], old["rest"], launch, motion)
            rows.append(dict(direction=sign, motion=motion, faster=faster, slower=slower,
                             unpushed=check,
                             **compare(single, double, motion, faster, slower)))
        if sorted(r["direction"] for r in rows) != [-1, 1]:
            raise ValueError("Need both directions")
        results[key] = dict(single=single, double=double, travelling=rows)
    return results


def run():
    data = acquire()
    return dict(records=data, results=infer(data, json.loads(INPUT.read_bytes())))


if __name__ == "__main__":
    print(json.dumps(run(), allow_nan=False, indent=2))
