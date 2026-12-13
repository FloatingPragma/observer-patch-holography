"""Calibrate the sender with passive charge-order phases on three contacts."""

from functools import cache
from hashlib import sha256
import json
from math import log, pi, sqrt

import numpy as np

from ....electric import CHARGE_THIRDS as Q, repair_terms, swap_term
from ..enclosure.transport.transfer.relay import measure as relay
from . import weak_coast as c

q = relay.q
SEED, TRIALS = 1553752664, 2**43
EPS = sqrt(log(32768/.01)/(2*TRIALS))+1e-10
RADIUS = 2*sqrt(2)*EPS
QUIET = "9e478dff64fcbc6c6aeb8da34ebc8b9ff8cfb7236441e762f2f841bce8c58da0"
RELAY = "bd546bdddae6a523de641b786388f98135e12b4dd29b29b11f1f1f6e66c2805c"
A, R = 664, 691
PEERS = (667, 688, 996)
LABEL = dict(V=0, C=1, U=4, L=5, D=6)
PAIRS = ("LU", "LC", "UC", "VC", "DC", "DU", "LV", "UV")
WAITS = 27


def saved(path, expected):
    data = path.read_text(encoding="utf-8").encode()
    if sha256(data).hexdigest() != expected:
        raise ValueError(f"Check receipt {path}")
    return json.loads(data)


@cache
def source():
    data, report = saved(q.OUT, QUIET), saved(relay.OUT, RELAY)
    if (report["source_sha256"] != QUIET or report["manifest_sha256"] != q.rings.MANIFEST
            or report["footprint"] != 79044661257994 or data["moves"] != list(map(list, q.MOVES))):
        raise ValueError("Check catalogue source")
    charts = [saved(path, digest) for path, digest in zip(
        (q.cut.leak.halo.PARENT, q.cut.leak.halo.HALO), data["chart_sha256"], strict=True)]
    edges, d, faces, area, _ = q.cut.source.esc.topology(
        {k: charts[0][k]+charts[1][k] for k in ("faces", "missing")})
    ids = sorted(set(sum(edges, ())))
    core, owners, _, _, _ = q.cut.chart()
    stocks = q.sharp(data["owners"])
    if sorted(stocks) != owners or (len(owners), len(ids), len(edges)) != (224, 349, 449):
        raise ValueError("Check the two apertures")
    # Close the charge account on this particular 100-face copy.
    extra = sorted(set(ids)-set(owners))
    stocks.update({i: 1 if k < 111 else 4 for k, i in enumerate(extra)})
    charges = [Q[stocks[i]] for i in ids]
    if sum(charges) or [j for i, j in edges if i == A] != list(PEERS):
        raise ValueError("Check the balanced preparation")
    D = np.array(d, float)
    field = D[:-1].T@np.linalg.solve(D[:-1]@D[:-1].T, charges[:-1])
    modes = np.array(faces, float)/np.sqrt(np.array(area.diagonal(), float).ravel())
    if np.max(abs(D@field-charges)) > 1e-9 or np.any(D@modes):
        raise ArithmeticError("Check divergence and all face columns")
    return core, edges, ids, stocks, field, D, modes, report


@cache
def stage(pair):
    core, edges, ids, stocks, field, D, _, report = source()
    center, peer = pair
    word = [(645, 653), (694, 700)]
    if center == "V":
        word.extend(map(tuple, report["park"]))
    if center in "UV":
        word.extend(q.MOVES)
    if center == "D":
        word.append((665, 998))
        word.extend(((664, 996), (996, 999), (997, 999), (996, 999), (664, 996)))
    # These transpositions use the same three colour tags on all C panels.
    swaps = {"C": ((667, 670), (688, 644), (996, 1016)),
             "U": ((667, 968), (996, 646)),
             "V": ((688, 690), (996, 665))}
    available = [i for i, link in enumerate(core) if A not in link and R not in link]
    for i, j in swaps[peer]:
        path = q.cut.source.path(i, j, core, available)
        word.extend(core[k] for k in path+path[-2::-1])
    shift, final, tags = q.stroke(stocks, edges, word)
    e = field+np.array(shift, float).ravel()
    if (final[A] != LABEL[center] or any(final[i] != LABEL[peer] for i in PEERS)
            or np.max(abs(D@e-[Q[final[i]] for i in ids])) > 1e-9
            or (peer == "C" and [tags[i] for i in PEERS] != [670, 644, 1016])):
        raise ValueError("Check labels, tags and cuts on the staged copy")
    for j in (A, *PEERS):
        held = final.copy()
        held[A], held[j] = held[j], held[A]
        if any(len(repair_terms(held[x], held[y])) != 1 for x, y in edges):
            raise ValueError(f"An ordinary contact would split {pair} at {j}")
    d = swap_term(final[A], final[PEERS[0]]).flux
    return dict(word=word, center=final[A], peers=[final[j] for j in PEERS],
                at_receiver=final[R], write=[d, -d]), e


@cache
def modes():
    """Self phases and c5 variances of the integrated incident readings."""
    _, edges, _, _, _, _, b, _ = source()
    indices = [edges.index((A, j)) for j in PEERS]
    w, basis = np.linalg.eigh(b.T@b)
    if min(w) <= 0 or max(w) >= 9:
        raise ArithmeticError("Check aperture spectrum")
    theta = np.arccos(1-w/18)
    projections = (b[indices]@basis)**2
    n = np.arange(WAITS+1)[:, None]
    response = n+((np.sin(n*theta)/np.sin(theta)-n)/w)@projections.T
    variance = 9*((np.sin(n*theta/2)/np.sin(theta/2))**2/np.sqrt(w*(1-w/36)))@projections.T
    return indices, response, variance


@cache
def incident(pair, pulse=False):
    """The actual staged field can include a different moving background on every panel."""
    indices, _, _ = modes()
    b = source()[6]
    e = stage(pair)[1].copy()
    if pulse:
        e += 2*b[:, 0]-b[:, 1]
    f = np.zeros(b.shape[1])
    readings = [np.zeros(3)]
    for _ in range(WAITS):
        readings.append(readings[-1]+e[indices])
        f -= b.T@e/3
        e += b@f/3
    return np.array(readings)


def contrasts(pair, prices, pulse=False, action=18, single=False, reduced=False):
    """On separate copies exchange on one spoke before vs after n free steps."""
    _, response, variance = modes()
    d = stage(pair)[0]["write"][0]
    if reduced and not single:
        raise ValueError("The reduced local gain is calibrated for one step only")
    gamma = (.5 if reduced else 1)/(6*action)
    count = 2 if single else WAITS+1
    angle = -gamma*(2*d*incident(pair, pulse)[:count]+d*d*response[:count])
    for k, j in enumerate(PEERS):
        def difference(i):
            return prices.get((i, pair[0]), 0.)-prices.get((i, pair[1]), 0.)

        angle[:, k] += np.arange(count)*(difference(A)-difference(j))/3
    if np.max(abs(np.diff(angle, axis=0))) >= pi/2:
        raise ArithmeticError("Outside calibrated phase range")
    return np.exp(1j*angle-2*(gamma*d)**2*variance[:count]*(action/18))


def acquire(rng, z):
    p = (1+np.stack((z.real, z.imag), axis=2))/2
    counts = rng.binomial(TRIALS, p)
    x, y = 2*counts.transpose(2, 0, 1)/TRIALS-1
    return counts.tolist(), x+1j*y


def angles(z):
    if np.min(abs(z)) <= RADIUS:
        raise ArithmeticError("Unresolved order comparison")
    error = np.arcsin(RADIUS/abs(z))
    changes = np.angle(z[1:]*np.conj(z[:-1]))
    if np.max(abs(changes)+error[:-1]+error[1:]) >= pi:
        raise ArithmeticError("Clock winding ambiguous")
    phase = np.cumsum(changes, axis=0).sum(axis=1)
    radius = (error[1:]+error[0]).sum(axis=1)
    return {n: c.interval(a, r) for n, (a, r) in enumerate(zip(phase, radius, strict=True), 1)}


def triangle(s):
    return c.combine((1, s["LC"]), (-1, s["LU"]), (-1, s["UC"]))


def decode(s, gain, n):
    response = c.combine((n, gain), (-1/6, triangle(s)))
    lower = c.combine((-1.5/n, s["LC"]), (-1/n, s["VC"]), (-9, gain),
                      (2.5/n, s["LU"]), (2.5/n, s["UC"]))
    upper = c.combine((1/n, s["UC"]), (-1/n, s["VC"]))
    double = c.combine((1, lower), (1/n, s["DC"]), (-1/n, s["LC"]))
    colour = c.combine((-1/n, s["VC"]), (-1/n, response))
    return dict(L=lower, U=upper, D=double, C=colour, self_phase=response)


def clock(s):
    """Only preparatory and final contacts. No repeated command enters the hand."""
    return c.combine((16/72, s["LU"]), (-9/72, s["LC"]))


def predict(s):
    upper = c.combine((1, s["UC"]), (-1, s["VC"]))
    return dict(DU=c.combine((1, s["LU"]), (1, s["DC"]), (-1, s["LC"])),
                LV=c.combine((1, s["LU"]), (1, upper)), UV=upper)


def survey(rng, prices, **settings):
    counts, records = {}, {}
    least, step = 1., 0.
    for pair in PAIRS:
        z = contrasts(pair, prices, **settings)
        least = min(least, float(np.min(abs(z))))
        step = max(step, float(np.max(abs(np.angle(z[1:]*np.conj(z[:-1]))))))
        counts[pair], sample = acquire(rng, z)
        records[pair] = angles(sample)
    end = max(records["LC"])
    s = {n: {pair: v[n] for pair, v in records.items()} for n in range(1, end+1)}
    gain = c.combine((-1/12, triangle(s[1])))
    readings = {n: decode(s[n], gain, n) for n in (1, 2, 9, WAITS) if n <= end}
    return dict(counts=counts, gain=gain, readings=readings, minimum_visibility=least,
                maximum_increment=step, held=predict(s[end]), actual=s[end], first=s[1],
                elapsed=c.ratio(clock(s[end]), clock(s[1])), hand=clock(s[end]))


def run():
    rng = np.random.default_rng(SEED)
    native = survey(rng, {})
    tied = source()[-1]["panels"]["00"]["vacancy"]
    if tied["half_plus_clock"] != tied["selective"]:
        raise ValueError("Check the two relay controls")
    return dict(seed=SEED, trials=TRIALS, source_sha256=QUIET, relay_sha256=RELAY,
                release=q.rings.RELEASE, archive_run=q.rings.RUN, footprint=79044661257994,
                manifest_sha256=q.rings.MANIFEST, prefix=q.rings.BASE,
                staging={pair: stage(pair)[0] for pair in PAIRS}, native=native,
                wave=survey(rng, {}, pulse=True), changed=survey(rng, {}, action=36),
                sender=survey(rng, {(A, "L"): -1/24}),
                receiver=survey(rng, {(R, "L"): 1/24}),
                distinctions=survey(rng, {(A, "D"): 1/12, (A, "U"): -1/36,
                                          (A, "C"): 1/72, (A, "L"): 1/8}),
                tied=tied["selective"],
                half_plus_clock=survey(rng, {(A, "L"): -1/24}, reduced=True, single=True),
                selective=survey(rng, {(R, "L"): 1/12}, single=True))


if __name__ == "__main__":
    print(json.dumps(run(), allow_nan=False, indent=2))
