"""A signed recoil and independent energy clock for the guarded Level 202 return."""
import json
from math import comb, cos, log, sin, sqrt

import numpy as np

from ....electric import repair_terms, swap_term
from .path_clock import HERE, checked

CATALOGUE = HERE.parent/"catalogue_balance"
ROUTE = "b10a7621e0b72d3d26971c92895761708a09bdb2244f472bceb2cbb36142a8f8"
TERMINAL = "fc64374729066f27cbf19345a4f888ddbb6aadda811ce17a3fccae9158d55c96"
LEAD, OTHER = 79044661257994, 79044080123329
MEMBERS = {"single": 1, "disjoint": 2, "shared": 2}
PUSH = (.5, 1., 1.5)
FILTER = 640
DELAY = 10
SHOTS = 2**40
# Six releases, six moving banks, one baseline, two signs per delay.
EPS = sqrt(2*log(2*6*7*2*DELAY/.01)/SHOTS)+1e-10
WEIGHTS = np.array([6*(-1)**(j+1)*comb(2*DELAY, DELAY-j)/(j*comb(2*DELAY, DELAY))
                    for j in range(1, DELAY+1)])
RADIUS = abs(WEIGHTS).sum()*EPS+1e-8


def guarded(stock):
    """Quiet guard, outward exchange to a blank probe, exact restoration."""
    term, *extra = repair_terms(stock, 0)
    if extra or term.collar is not None:
        return None
    t = swap_term(stock, 0)
    u = swap_term(t.left, t.right, t.flux)
    if (u.left, u.right, u.flux) != (stock, 0, 0):
        raise ArithmeticError("Probe changed the word")
    return t.flux


def booking():
    route = checked(CATALOGUE/"route.json", ROUTE)
    terminal = checked(CATALOGUE/"terminal.json", TERMINAL)
    manifest = checked(HERE.parents[2]/"runs/level202-r7904/manifest.json", route["manifest"])
    if (route["manifest"] != terminal["manifest_sha256"] or route["lead"] != LEAD or
            manifest["release"] != route["release"] or manifest["run"] != route["run"]):
        raise ValueError("Wrong route or release")
    selected = {t["id"]: t for t in route["selected"]}
    pair = next(t for t in route["pairs"] if t["ids"] == [OTHER, LEAD])
    terms = next(t for t in terminal["trial_75"] if t["component"] == LEAD)
    a, b = selected[LEAD], selected[OTHER]
    if (terms["offsets"] != a["offsets"][:3] or terms["joint"] != [2, 2] or
            terms["rows"] != a["rows"][:3] or a["sharpThirds"] != b["sharpThirds"] or
            a["sharpThirds"] != -3 or set(a["offsets"]) & set(b["offsets"]) or
            pair["tagCount"] != 2 or [guarded(i) for i in range(7)] !=
            [r["guarded"] for r in route["calibration"]]):
        raise ValueError("Missing partner or receiver control")
    return a["offsets"], b["offsets"]


def route(two, gain):
    """Enumerate the two oriented cuts and each dressed vacancy crossing."""
    words = [(5, 5, 0), (5, 0, 5), (0, 5, 5)] if two else [
        (5, 0, 0), (0, 5, 0), (0, 0, 5)]
    flux = [(0, 0), (0, 3) if two else (3, 0), (3, 3)]
    h = np.diag([sum(x*x for x in f)/36 for f in flux])
    locations = []
    for i, word in enumerate(words):
        # C and B each use their spare vacancy. Count the two endpoints independently.
        locations.append(guarded(word[1])//3+2*(guarded(word[2])//3))
        for k in (0, 1):
            t = swap_term(word[k], word[k+1], flux[i][k])
            j = words.index(word[:k]+(t.left, t.right)+word[k+2:])
            after = list(flux[i])
            after[k] = t.flux
            if tuple(after) != flux[j]:
                raise ArithmeticError("Unsigned exchange")
            h[i, i] += gain/2
            h[j, i] -= gain/2
    return h, np.array(locations)


def filter_at_source(h):
    levels, u = np.linalg.eigh(h)
    coeff = u[0]*((1+np.exp(-1j*levels))/2)**FILTER
    success = np.linalg.norm(coeff)**2
    sine = np.linalg.norm(coeff[1:])/sqrt(success)
    if sine > 1e-10 or success < .001 or min(levels) < 0 or max(levels) > 2:
        raise ArithmeticError("Unresolved stationary line")
    return u@coeff/sqrt(success), success, sine


def setup(name, gain):
    h, x = route(name == "shared", gain)
    v, keep, sine = filter_at_source(h)
    if name == "disjoint":
        h = np.kron(h, np.eye(3))+np.kron(np.eye(3), h)
        x = np.add.outer(x, x).ravel()
        v = np.kron(v, v)
    return h, x/MEMBERS[name], v, keep, sine


def exposure(name, gain, push):
    """All joint positions and imaginary Ramsey signs, sampled on the same initial bank."""
    h, x, v, _, _ = setup(name, gain)
    levels, u = np.linalg.eigh(h)
    t = np.arange(1, DELAY+1)/3
    a = u.T@(np.exp(1j*push*x)*v)
    evolved = (np.exp(-1j*np.outer(t, levels))*a)@u.T
    z = np.exp(1j*MEMBERS[name]*t)*(evolved@(u@a).conj())
    return abs(evolved)**2, -z.imag


def bank(name, gain, rng):
    _, _, _, acceptance, _ = setup(name, gain)
    delays = []
    for p in (0., *[s*k for k in PUSH for s in (-1, 1)]):
        prob, quadrature = exposure(name, gain, p)
        hist = [rng.multinomial(SHOTS, f).tolist() for f in prob]
        flags = rng.binomial(SHOTS, (1+quadrature)/2).tolist()
        # Each bank starts with the required negative singles. Keep successes while
        # preparing the second independent route. No synchronized retry is assumed.
        rejected = rng.negative_binomial(2*DELAY*SHOTS, acceptance,
                                         size=2 if name == "disjoint" else 1).tolist()
        delays.append(dict(positions=hist, phase=flags, rejected=rejected))
    return delays

def infer(name, delays):
    n = MEMBERS[name]
    if len(delays) != 1+2*len(PUSH):
        raise ValueError("Incomplete recoil sequence")
    # These are the detector labels from guarded B,C contacts, in word order.
    score = {"single": np.arange(3), "shared": np.arange(1, 4)/2,
             "disjoint": np.add.outer(np.arange(3), np.arange(3)).ravel()/2}[name]
    readings = []
    for row in delays:
        pos, phases, lost = (np.asarray(row[key]) for key in ("positions", "phase", "rejected"))
        if (pos.shape != (DELAY, len(score)) or phases.shape != (DELAY,) or
                lost.shape != (2 if name == "disjoint" else 1,) or
                any(t.dtype.kind not in "iu" or t.min() < 0 for t in (pos, phases, lost)) or
                pos.max() > SHOTS or np.any(pos.sum(axis=1) != SHOTS) or phases.max() > SHOTS):
            raise ValueError("Malformed receiver counts")
        readings.append((WEIGHTS@(pos@score/SHOTS), WEIGHTS@(2.*phases/SHOTS-1)))
    estimates = []
    for i, p in enumerate(PUSH):
        minus, plus = readings[1+2*i:3+2*i]
        v = (plus[0]-minus[0])/2
        k = (plus[1]+minus[1])/2-readings[0][1]
        if v <= RADIUS or k <= 2*RADIUS:
            raise ValueError("Unresolved motion or work")
        estimates.append(dict(push=p, speed=v, gain=k,
                              by_motion=[n*sin(p/n)/(v+s*RADIUS) for s in (1, -1)],
                              by_work=[n*n*(1-cos(p/n))/(k+s*2*RADIUS) for s in (1, -1)]))
    bounds = [e[key] for e in estimates for key in ("by_motion", "by_work")]
    lo, hi = max(x[0] for x in bounds), min(x[1] for x in bounds)
    if lo > hi:
        raise ValueError("Work and displacement incompatible")
    return dict(inertia=[lo, hi], settings=estimates)


def shell_check(settings, split):
    """Test every positive rest energy by splitting the candidate set in two."""
    intervals = []
    previous = 0.
    for row in settings:
        k, v = row["gain"], row["speed"]
        if k-2*RADIUS <= previous or v <= RADIUS or split <= 0:
            raise ValueError("Unresolved gain or speed")
        previous = k+2*RADIUS
        bounds = []
        for side in (-1, 1):
            x = k-side*2*RADIUS
            bounds.append((v+side*RADIUS)**2*(x+split)**2/(x*(x+2*split)))
        intervals.append(bounds)
    if len(intervals) != 3:
        raise ValueError("Need three independently measured gains")
    excluded = intervals[1][0] > max(intervals[0][1], intervals[2][1])
    return dict(split=split, speed_squared=intervals, excluded=bool(excluded))


# B is the centre. The two paths from AB to CD exchange the assignments.
OCCUPIED = ((0, 1), (0, 2), (1, 2), (2, 3), (1, 3), (0, 3))
BRANCHES = ((0, 1), (1, 2), (1, 3))


def junction(gain, opening=0, odd=False):
    """Compile the two-body motion after opening B's spare contact to D."""
    words = [tuple(5*int(i in pair) for i in range(4)) for pair in OCCUPIED]
    cuts = [(3*int(0 not in pair), 3*int(2 in pair), opening+3*int(3 in pair))
            for pair in OCCUPIED]
    h = np.diag([(sum(x*x for x in cut)-opening**2)/36 for cut in cuts])
    both = []
    for i, word in enumerate(words):
        # C uses E. D uses B in reverse. Only a quiet positive crossing counts.
        d, b = word[3], word[1]
        term, = repair_terms(d, b, -cuts[i][2])
        forward = swap_term(term.left, term.right, term.flux)
        both.append(guarded(word[2]) == 3 and forward.flux-term.flux == 3)
        for k, (left, right) in enumerate(BRANCHES):
            t = swap_term(word[left], word[right], cuts[i][k])
            out = list(word)
            out[left], out[right] = t.left, t.right
            j = words.index(tuple(out))
            after = list(cuts[i])
            after[k] = t.flux
            if tuple(after) != cuts[j]:
                raise ArithmeticError("Unpaid junction crossing")
            if i == j:
                continue
            # Odd transport is a comparison sector. Keep all diagonal prices fixed.
            sign = -1 if odd and any(word[left+1:right]) else 1
            h[i, i] += gain/2
            h[j, i] -= sign*gain/2
    if both != [False, False, False, True, False, False]:
        raise ArithmeticError("Ambiguous joint flag")
    return h


def coincidence(gain, opening, odd, ticks):
    values, u = np.linalg.eigh(junction(gain, opening, odd))
    phase = np.exp((-1j/3)*ticks*values)
    return abs((u[3]*u[0])@phase)**2


def junction_test():
    """Simulated positive-sector trials, with odd alternatives kept as predictions."""
    shots = 2**20
    radius = sqrt(log(2*8/.01)/(2*shots))
    rng = np.random.default_rng(LEAD+1)
    results = []
    for gain in (1., .5):
        for opening in (0, 1):
            for ticks in (6, 12):
                p, q = (coincidence(gain, opening, sign, ticks) for sign in (False, True))
                flags = int(rng.binomial(shots, p))
                results.append(dict(gain=gain, opening=opening, ticks=ticks,
                                    positive=p, odd=q, flags=flags,
                                    tolerance=sqrt(max(0., flags/shots-radius))*3/ticks
                                    if not opening else None))
    return dict(shots=shots, radius=radius, trials=results)



def run():
    a, b = booking()
    rng = np.random.default_rng(LEAD)
    rows = []
    for gain in (1., .5):
        for name in MEMBERS:
            counts = bank(name, gain, rng)
            reading = infer(name, counts)
            if name == "single":
                reading["shell"] = shell_check(reading["settings"], 1. if gain == 1 else 1/3)
            rows.append(dict(name=name, gain=gain, counts=counts, **reading))
    return dict(lead=a, other=b, shots=SHOTS, radius=RADIUS, rows=rows, junction=junction_test())


if __name__ == "__main__":
    print(json.dumps(run(), allow_nan=False))
