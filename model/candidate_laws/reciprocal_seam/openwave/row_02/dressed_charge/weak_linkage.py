"""Motion on the measured four with a balanced electric translation every field step."""

from functools import cache
import json
from math import asin, cos, log, sin, sqrt

import numpy as np

from ....electric import CHARGE_THIRDS as Q, swap_term
from . import weak_step as step

q = step.c.relay.q
SEED = 79044661258307
TRIALS = 2**50
DEPTH, CLOCK, WAITS = 32, 128, 3200
TAU = .25
LOG = log(2048/.01)
A, B, H, X = 664, 667, 688, 665
POTENTIAL = {A: 1, H: 1, B: -1, X: -1}
PLUS = np.array([[1., 1.], [1., -1.]])/sqrt(2)


chart = cache(q.cut.chart)


@cache
def source():
    record = step.hop.source()
    links = chart()[0]
    park = tuple(links.index(tuple(e)) for e in json.loads(step.c.relay.OUT.read_bytes())["park"])
    base = q.sharp(json.loads(q.OUT.read_bytes())["owners"])
    prepared, _ = q.prepare(base, links, 0, 0)
    _, end, _ = q.cut.source.stroke(prepared, links, park)
    assert (end[A], end[B], end[X]) == (5, 4, 0)
    return record, end


def path(*slots):
    """Transpose the endpoints, restoring every intermediate slot."""
    edges = list(zip(slots, slots[1:]))
    return edges+edges[-2::-1]


def route(extra):
    """Return setup and the conditional spectator programme as actual slot pairs."""
    setup = [((B, 0), (X, 0)), ((X, 1), (670, 0)), ((X, 2), (998, 0)),
             ((666, 0), (689, 0))]
    if extra:
        setup += path((X, 0), (670, 0), (658, 0))
    travel = [((H, 0), (644, 0)), ((H, 1), (691, 0)),
              ((X, 1), (670, 0)), ((X, 2), (998, 0))]
    return setup, travel+path((996, 0), (A, 0), (B, 0), (666, 0))


def book(stocks, links, programme):
    flux = np.zeros(len(links), dtype=int)
    for i, j in programme:
        e = tuple(sorted((i[0], j[0])))
        k = links.index(e)
        x = swap_term(stocks.get(i, 0), stocks.get(j, 0))
        stocks[i], stocks[j] = x.left, x.right
        flux[k] += x.flux if i[0] < j[0] else -x.flux
    return flux


@cache
def work(extra):
    """The two blanks add zero charge. Only the mobile L enters the Gauss check."""
    links, owners, incidence, faces, stars = chart()
    assert POTENTIAL.keys() <= stars
    stocks = {(i, 0): v for i, v in source()[1].items()}
    setup, travel = route(extra)
    book(stocks, links, setup)
    before = stocks.copy()

    def charges():
        out = np.zeros(len(owners), dtype=int)
        for (i, _), v in stocks.items():
            out[owners.index(i)] += Q[v]
        return out

    charge = charges()
    motion = [((A, 0), (B, 0))]+travel
    flux = book(stocks, links, motion)
    assert stocks[A, 0] == 0 and stocks[B, 0] == 5
    p = np.array([POTENTIAL.get(i, 0) for i in owners])
    assert np.array_equal(flux, np.asarray(incidence, dtype=int).T@p)
    assert np.array_equal(charges()-charge, np.asarray(incidence, dtype=int)@flux)
    assert not (np.asarray(faces, dtype=int).T@flux).any()
    assert np.array_equal(book(stocks, links, motion[::-1]), -flux)
    assert all(stocks[s] == before.get(s, 0) for s in stocks)
    return int(flux@flux+2*(p@charge))


def pulse(v, t, n=1):
    return (cos(t/(2*n))+1j*v*sin(t/(2*n)))**n


def contact():
    """One matched pair in the location parity basis."""
    _, _, d, e, w = step.opening()
    return pulse(e, 1/16)*np.array([pulse(d+s*w, 1/16) for s in (1, -1)])


def delay(programme):
    """Clock-address test at B, with one neutral dimer rate on every route."""
    if programme == "off":
        return np.ones(2, dtype=complex)
    k = {"edges": ((5-sqrt(5))/30, step.c.detector()[0][1]/30),
         "all": (12/66, 16.5/66)}[programme]
    return np.array([pulse(1-2*v, TAU, CLOCK) for v in k])


def field(extra, action=18):
    return np.array([1., np.exp(-1j*work(extra)/(6*action))])


def launch(rng):
    return int(rng.binomial(TRIALS, step.opening()[1]))


def readings(rng, diagonal):
    """Absolute rates and the two signs after DEPTH identical waits or pairs."""
    a, b = diagonal**DEPTH
    rows = []
    for p, r in ((abs(a)**2, 0.), (abs(b)**2, 0.),
                 (abs(a+b)**2/4, abs(a-b)**2/4),
                 (abs(a-1j*b)**2/4, abs(a+1j*b)**2/4)):
        n = launch(rng)
        assert p+r < 1+1e-12
        p = min(1., p)
        r = min(1-p, r)
        rows.append(rng.multinomial(n, [p, r, 1-p-r]).tolist())
    return rows


def error(n):
    return sqrt(LOG/(2*n))+1e-10


def decode(rows):
    radius = []
    for k, _, r in rows[:2]:
        n = k+r
        f = k/n
        h = error(n)
        assert f > h
        radius.append(((f-h)**(.5/DEPTH), min(1., f+h)**(.5/DEPTH)))
    z = 0j
    e = 0.
    for sign, (x, y, r) in zip((1, 1j), rows[2:], strict=True):
        n = x+y+r
        z += sign*(x-y)/n
        e += (2*error(n))**2
    # Calibrated first arc, |DEPTH*phase| < pi/2.
    assert z.real > sqrt(e)
    angle = float(np.angle(z)/DEPTH)
    uncertainty = asin(sqrt(e)/abs(z))/DEPTH
    diag = np.array([sum(v)/2 for v in radius])*np.exp(1j*np.array([0., angle]))
    norm_error = max((u-l)/2 for l, u in radius)+uncertainty
    return diag, norm_error, [angle-uncertainty, angle+uncertainty]


def flight(h, electrical, local):
    one = np.diag(electrical*local)@PLUS@np.diag(h)@PLUS
    return np.linalg.matrix_power(one, WAITS)[:, 0]


def forecast(calibration, name, pilot):
    """Use only the three independent calibration tables."""
    h, a, _ = decode(calibration["pair"])
    f, b, _ = decode(calibration[pilot])
    m, c, _ = decode(calibration[name])
    amplitude = abs(flight(h, f, m)[1])
    rho = min(1., float(max(abs(h)))+a)
    bound = WAITS*rho**(WAITS-1)*(a+b+c)+1e-10
    return [float(max(0., amplitude-bound)**2), float((amplitude+bound)**2)]


def clock(rng):
    return int(rng.binomial(TRIALS, (1+sin(TAU))/2))


def inverse(data, name):
    k = data["dimer"][name]
    tau = [asin(2*(k/TRIALS+s*error(TRIALS))-1) for s in (-1, 1)]
    lo, hi = decode(data["calibration"][name])[2]
    # Two pulse angles, each bounded by integrating the phase derivative.
    bend = CLOCK*tau[-1]**3/(2*CLOCK)**3
    return dict(time=tau, price=[30*(-hi-bend)/tau[-1], 30*(-lo+bend)/tau[0]])


def replay(data):
    cal = data["calibration"]
    result = {}
    for key, row in data["arrivals"].items():
        name, pilot = key.split("/")
        stay, received, _ = row
        n = sum(row)
        f = received/n
        result[key] = dict(prediction=forecast(cal, name, pilot),
                           measured=[f-error(n), f+error(n)],
                           fraction=received/(stay+received))
    return dict(local={p: inverse(data, p) for p in ("edges", "all")},
                field={p: decode(cal[p])[2] for p in ("even", "tilt", "changed")},
                results=result)


def run():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    rng = np.random.default_rng(SEED)
    electric = {"even": field(False), "tilt": field(True), "changed": field(True, 36)}
    controls = {"pair": contact(), **electric, "edges": delay("edges"), "all": delay("all")}
    cal = {key: readings(rng, v) for key, v in controls.items()}
    cal["off"] = readings(rng, delay("off"))
    data = dict(source=source()[0], seed=SEED, trials=TRIALS, waits=WAITS,
                calibration=cal, dimer={p: clock(rng) for p in ("edges", "all")},
                arrivals={})
    for name, pilot in (("off", "even"), ("off", "tilt"), ("edges", "tilt"),
                        ("all", "tilt"), ("edges", "changed")):
        y = abs(flight(contact(), electric[pilot], delay(name)))**2
        n = launch(rng)
        row = rng.multinomial(n, [*y, 1-sum(y)]).tolist()
        data["arrivals"][name+"/"+pilot] = row
        if name == "edges" and pilot == "tilt":
            data["signs"] = step.arrival_signs(rng, row[1], False)
    return dict(**data, inferred=replay(data))


if __name__ == "__main__":
    print(json.dumps(run(), allow_nan=False, indent=2))
