"""Read the wave number of a temporal line from separate spatial comparisons."""

import argparse
from hashlib import sha256
import json
from math import sin

from flint import acb, arb
import numpy as np

from . import experiment as e, fringes as f

OUTPUT = e.HERE / "spatial.json"
SEED = 202612171958
N = 2**60
WIDTH = 512
SITES = np.arange(6, 75, 2)
# Selected after the first park survey. The first is the apparent boundary line.
TUNINGS = (-2.256427, -2.158741, -2.117840, -2.069120, -2.017520, -1.964708)


def window():
    # Absolute difference of two sums of four independent discrete delays.
    w = np.ones(WIDTH)/WIDTH
    a = np.convolve(w, w)
    b = np.convolve(a, a)
    c = np.convolve(b, b[::-1])[len(b)-1:]
    c[1:] *= 2
    assert min(c) >= 0 and abs(c.sum()-1) < 1e-13
    return c


def motion(root=None):
    pulse, idle, turns = f.settings("sphere", -3, root)
    n = len(turns[0])-1
    split = pulse[0, :2, :2]
    hold = np.diag(idle[0, :2, :2])
    delays = hold[None, :]**(19*np.arange(4)[:, None])
    # Isolate each line contact for two visits. Reading no negative
    # at the old end retains both the parked and transported alternatives.
    p, a = 1, 1
    gains = [1]
    for j in range(1, n):
        step, = [u for u in turns if abs(u[j+1, j]) > .1]
        pair = step[j:j+2, j:j+2]
        p *= step[0, 0]**2
        a *= (pair @ pair)[1, 0]
        gains.append((a/p)**2)  # return by the same symmetric gates
    u = np.linalg.multi_dot(list(turns[::-1]))
    v = u[1:, 1:]/u[0, 0]
    return v, np.asarray(gains), delays*split[0]*split[:, 1]


def probabilities(root=None):
    v, gains, arms = motion(root)
    m = window()
    x = np.eye(len(v))[:, SITES]
    raw = []
    for _ in m:
        raw.append(x[SITES, np.arange(len(SITES))])
        x = v @ x
    # Require the return at the chosen launch site or the parked site.
    # A rejected guide or a different return gives zero, never a retry.
    z = np.array(raw)*gains[SITES]
    p = abs(arms[:, 0] + z[:, :, None]*arms[:, 1])**2
    yield "open", p[0]
    for angle in TUNINGS:
        weighted = m*np.exp(1j*angle*np.arange(len(m)))
        signals = np.einsum("i,ijk->jk", weighted, p)
        # One public binary report. On a hit use the signed cosine or
        # sine as its mean. On any miss or preparation loss answer fairly.
        yield str(angle), .5+.5*np.concatenate([signals.real, signals.imag], axis=1)


def experiment(root=None):
    rng = np.random.default_rng(SEED)
    shots = {}
    for key, p in probabilities(root):
        centres = np.rint(p*10**9).astype(np.int64)
        shots[key] = f.sample(rng, centres*10).tolist()
    return dict(seed=SEED, trials=N, width=WIDTH, sites=SITES.tolist(),
                parent=sha256(f.OUTPUT.read_bytes()).hexdigest(), shots=shots)


def leakage(angle, points, error):
    distances = abs(np.angle(np.exp(1j*(points-angle))))
    i = np.argmin(distances)
    eps = distances[i] + error[i]
    sep = float(np.min(np.delete(distances-error, i)))
    if not (eps < .0002 and sep > .04):
        raise ValueError("Unresolved filter.")
    return arb(float(points[i]), float(error[i])), (1/(WIDTH*sin(sep/2)))**8 + 1e-13


def intensities(data, points, errors, calibration):
    """Enclose one common positive multiple of every line weight by site."""
    if data["width"] != WIDTH or data["parent"] != sha256(f.OUTPUT.read_bytes()).hexdigest():
        raise ValueError("Incompatible parking experiment.")
    a, b, c, d = calibration
    co = (d-c+b-a)/(2*(c-b))
    si = (1-co**2).sqrt()
    n = data["trials"]
    if n != N or data["sites"] != SITES.tolist():
        raise ValueError("Incompatible spatial survey.")
    width = (arb(20)/n).sqrt()+arb("7e-10")

    def fringe(row, signed=False):
        a, b, c, d = [arb(k)/n + arb(0, width) for k in row]
        if signed:
            a, b, c, d = (2*x-1 for x in (a, b, c, d))
        if not (d-c+b-a).overlaps(2*co*(c-b)):
            raise ValueError("Inconsistent delay.")
        mid = (a+c-2*co*b)/(2-2*co)
        x = a-mid
        return acb(x, (b-mid-co*x)/si)

    opening = [fringe(row) for row in data["shots"]["open"]]
    if not all(abs(v) > .4 for v in opening):
        raise ValueError("The launch did not preserve the reference.")
    for angle in TUNINGS:
        point, leak = leakage(angle, points, errors)
        table = {}
        for j, scale, row in zip(data["sites"], opening, data["shots"][str(angle)], strict=True):
            c = fringe(row[:4], True)/scale
            s = fringe(row[4:], True)/scale
            table[j] = c.real+s.imag+arb(0, leak)
        yield point, table


def contrast(table, spacing):
    # For A + B cos(2 q j) + C sin(2 q j), first differences have
    # characteristic roots exp(±2 i q spacing). Intersect all tests.
    result = None
    for j in table:
        if j+3*spacing not in table:
            continue
        a, b, c, d = (table[j+i*spacing] for i in range(4))
        if 0 not in c-b:
            value = (d-c+b-a)/(2*(c-b))
            result = value if result is None else result.intersection(value)
    if result is None:
        raise ValueError("No spatial contrast.")
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ldc")
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    if args.write and not args.ldc:
        parser.error("Use a Collider checkout to generate the record.")
    data = experiment(args.ldc)
    if args.write:
        text = json.dumps(data, separators=(",", ":"), sort_keys=True).replace("],[", "],\n[")
        OUTPUT.write_text(text+"\n", encoding="utf-8", newline="\n")
    else:
        assert data == json.loads(OUTPUT.read_bytes())
