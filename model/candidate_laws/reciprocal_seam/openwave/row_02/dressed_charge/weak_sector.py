"""A stationary lower, two conserved travelling labels and the passive current sum."""

from hashlib import sha256
import json
from math import acos, asin, exp, factorial, log, pi, sin, sqrt
from pathlib import Path

import numpy as np

from ..enclosure.transport.transfer import measure as transfer
from .loop_scale import displacement

HERE = Path(__file__).parent
PARENT = Path(transfer.__file__).with_name("readings.json")
MANIFEST = HERE.parents[2]/"runs/level202-r7904/manifest.json"
SEED = 79044661258201
ATTEMPTS = 2**51
DEGREE = 16
PITCH = pi/3
NU = 3*acos(2/3)
Z = 3/sqrt(6*36*3*sin(NU/3))
EVEN, ODD = 7/36, 17/72
GUARD = 1e-10
# Checked from the preparation. Common cap on the sine between a
# prepared vector and the lowest line in its momentum sector.
MISS = 1.5e-6


def source():
    parent = json.loads(PARENT.read_bytes())
    if (parent["manifest_sha256"] != sha256(MANIFEST.read_bytes()).hexdigest()
            or parent["sites"] != transfer.t.SITES):
        raise ValueError("Check aperture against Level 202")
    route = parent["cases"]["024"]["paths"]["return"]["program"]
    blocks = [0]
    for e in route:
        if e == -1:
            blocks.append(0)
        else:
            blocks[-1] += 1 if e == sum(blocks) % 6 else -1
    if blocks != [3, -4, 3]:
        raise ValueError("Wrong closing word")
    for j in range(6):
        profile = transfer.stationary(j, (0, 2, 4))
        price = transfer.t.cost(profile, 0)
        if 216*price != 42+9*(j % 2):
            raise ValueError("Wrong static price")
        for direction in (-1, 1):
            site, field, magnetic = j, profile, [0]
            for edge in route:
                if edge == -1:
                    field, magnetic = transfer.CHART.step(field, magnetic)
                    continue
                a = (j+direction*edge) % 6
                b = (a+direction) % 6
                if site not in (a, b):
                    raise ValueError("Lower left the requested hop")
                other = b if site == a else a
                index = site if other == (site+1) % 6 else other
                labels = (5, 0) if index == site else (0, 5)
                shift = transfer.t.swap_term(*labels).flux
                field = tuple(v+shift*(i == index) for i, v in enumerate(field))
                site = other
            if (site != (j+2*direction) % 6 or any(magnetic) or
                    tuple(field) != transfer.stationary(site, (0, 2, 4))):
                raise ValueError("Field or lower failed to arrive")
    return dict(manifest=parent["manifest_sha256"], sites=parent["sites"],
                input=sha256(PARENT.read_bytes()).hexdigest())


def matrices(gain, p, degree=DEGREE):
    # Translation by two has eigenvalue exp(-2ip). A single physical
    # exchange flips parity AND writes to the oscillator.
    n = degree+1
    t = np.exp(-1j*p)*np.kron([[0, 1], [1, 0]], displacement(Z, degree))
    t2 = np.exp(-2j*p)*np.kron(np.eye(2), displacement(2*Z, degree))
    price = np.repeat([EVEN, ODD], n)+NU*np.tile(np.arange(n), 2)
    h = np.diag(price+gain)-gain*(t+t.conj().T)/2
    return h, t, t2


def columns():
    """Forward hop, n free records and optionally the reverse hop."""
    z = Z*np.exp(-1j*NU/3*np.arange(16))
    shifts = np.stack((z-Z, z))
    norm = np.exp(-abs(shifts)**2/2)
    return np.stack([norm*shifts**k/sqrt(factorial(k)) for k in range(DEGREE+1)], axis=1)


def prepare(gain, p):
    h, step, twice = matrices(gain, p)
    _, vectors = np.linalg.eigh(h)
    # Choose the route amplitudes before any detector is used. Retain the
    # number expansion of the assembled arms to test this synthesis.
    target = vectors[:, 0].reshape(2, -1)
    forms = columns()
    coeff = np.stack([np.linalg.lstsq(b[:8], x[:8], rcond=None)[0]
                      for b, x in zip(forms, target, strict=True)])
    charge = (forms@coeff[:, :, None]).ravel()
    length = np.linalg.norm(charge)
    charge /= length
    scale = sqrt(3)*np.sum(abs(coeff))
    success = (length/scale)**2

    # Leakage of a normalized coherent vector above DEGREE, including
    # the number-weighted term and the full hop before projection.
    def tail(a):
        return a**(DEGREE+1)/sqrt(factorial(DEGREE+1))

    factor = scale/length
    err = factor*tail(2*Z)
    if err > 1e-12:
        raise ArithmeticError("Coherent tail too large")
    e = np.vdot(charge, h@charge).real
    residual = (np.linalg.norm(h@charge-e*charge)+GUARD
                +factor*(gain*tail(3*Z)+(2*gain+ODD+abs(e)+NU*(DEGREE+2))*tail(2*Z)))
    # Min-max after excluding the lowest vacuum direction in this sector.
    top = np.linalg.eigvalsh(h[::DEGREE+1, ::DEGREE+1])[1]
    floor = EVEN+NU
    b2 = gain**2*(1-exp(-Z**2))
    gap = (top+floor-sqrt((top-floor)**2+4*b2))/2-GUARD-e
    if gap <= 0 or residual >= MISS*gap or 3*residual >= MISS:
        raise ArithmeticError("Unresolved stationary line")
    return dict(h=h, step=step, twice=twice, vector=charge, energy=e, gain=gain,
                p=p, success=success, residual=residual, gap=gap, coeff=coeff/length)


def sign(rng, probability, mean):
    n = int(rng.binomial(ATTEMPTS, probability))
    if abs(mean) > 1+GUARD:
        raise ValueError("Invalid pointer probability")
    m = int(rng.binomial(n, np.clip((1+mean)/2, 0., 1.)))
    return [ATTEMPTS-n, n-m, m]


def quadratures(rng, probability, value):
    return [sign(rng, probability, a) for a in (value.real, value.imag)]


def translation(x, p):
    """Interfere the two returned routes on the six positions, oscillator included."""
    # The Weyl phase of the three blocks is unchanged on reversing all kicks.
    # Its common free rotation is retained on both arms.
    n = len(x)//2
    sides = np.arange(6)
    input_rows = x.reshape(2, n)[sides % 2]*np.exp(1j*p*sides[:, None])/sqrt(3)

    def travel(direction):
        shift = 0j
        phase = np.zeros(6)
        place = sides.copy()
        for i, block in enumerate((3, -4, 3)):
            place = (place+direction*block) % 6
            delta = direction*block*Z
            phase += (delta*shift.conjugate()).imag
            shift += delta
            if i == 2:
                break
            shift *= np.exp(-1j*NU/3)
            phase -= np.where(place % 2, ODD, EVEN)/3
        if abs(shift) > 1e-14:
            raise ArithmeticError("Unreturned oscillator")
        out = np.empty_like(input_rows)
        out[place] = input_rows*np.exp(1j*(phase[:, None]-2*NU*np.arange(n)/3))
        return out

    return np.vdot(travel(1), travel(-1))


def read(rng, arm):
    t, u = arm["step"], arm["twice"]
    x, p = arm["vector"], arm["success"]
    parity = np.repeat([1, -1], DEGREE+1)
    return dict(
        transport=quadratures(rng, p, translation(x, arm["p"])),
        step=quadratures(rng, p, np.vdot(x, t@x)),
        two=sign(rng, p, np.vdot(x, u@x).real),
        parity=sign(rng, p, np.vdot(x, parity*x).real),
        joint=sign(rng, p, np.vdot(x, parity*(u@x)).real),
        gap=float(arm["gap"]), residual=float(arm["residual"]),
    )


def compare(rng, base, arm):
    # Balance the two successful arms. A slot phase removes just the
    # spatial factor before the pointer, without postselecting a position.
    prob = 2/(1/base["success"]+1/arm["success"])

    def dwell(line, t):
        energy, v = np.linalg.eigh(line["h"])
        return v@(np.exp(-1j*t*energy)*(v.conj().T@line["vector"]))

    return [quadratures(rng, prob, np.vdot(dwell(base, t), dwell(arm, t))) for t in (0, 1, 3)]


def acquire(gain):
    rng = np.random.default_rng(SEED+int(gain == .5))
    rest = prepare(gain, 0)
    moving = [prepare(gain, p) for p in (PITCH, -PITCH)]
    return dict(clock=sign(rng, 1., np.cos(gain)), rest=read(rng, rest),
                moving=[dict(**read(rng, arm), fringes=compare(rng, rest, arm)) for arm in moving])


def decode(row, extra=2*MISS):
    if (len(row) != 3 or sum(row) != ATTEMPTS or min(row) < 0
            or any(type(n) is not int for n in row)):
        raise ValueError("Invalid trial accounting")
    _, low, high = row
    if not low+high:
        raise ValueError("Missing signal")
    e = sqrt(2*log(256/.01)/(low+high))+extra+GUARD
    mean = (high-low)/(high+low)
    return mean-e, mean+e


def angle(pair):
    # Allow for the launch error in two arms and both finite evolutions.
    lo, hi = np.array([decode(row, 10*MISS) for row in pair]).T
    mean = complex(*((lo+hi)/2))
    radius = np.linalg.norm(hi-lo)/2
    if abs(mean) <= radius:
        raise ValueError("Unresolved coherence")
    return np.angle(mean), asin(radius/abs(mean))


def energy(fringes):
    start, error = angle(fringes[0])
    out = []
    for t, pair in zip((1, 3), fringes[1:], strict=True):
        end, e = angle(pair)
        difference = np.angle(np.exp(1j*(start-end)))
        if not error+e < difference < pi-error-e:
            raise ValueError("Wrapped Ramsey phase")
        out.append([(difference-error-e)/t, (difference+error+e)/t])
    return out


def inertia(rest, gain):
    a, b = gain
    lo, hi = decode(rest["step"][0])
    tl, th = decode(rest["two"])
    zl, zh = decode(rest["parity"])
    ul, uh = decode(rest["joint"])
    d0, d1 = (1-th)/2, (1-tl)/2
    s0 = NU*Z**2*(1-d1)+(zl-uh)/48
    s1 = NU*Z**2*(1-d0)+(zh-ul)/48
    gap = NU-(ODD-EVEN)/2-b*(1-exp(-Z**2/2))
    if min(gap, s0, d0, lo) <= 0:
        raise ValueError("Unresolved current response")
    lower = a*lo-2*b*b*d1/gap
    upper = b*hi-2*a*a*d0*d0/s1
    if not 0 < lower <= upper:
        raise ValueError("Inconsistent moment bounds")
    return dict(inertia=[1/upper, 1/lower], instant=[1/(b*hi), 1/(a*lo)],
                normalized_variance=[d0, d1], normalized_first=[s0, s1])


def label(arm):
    x, y = [decode(z, 0.) for z in arm["transport"]]
    sectors = [s for s in (-1, 0, 1) if x[0] <= np.cos(2*s*PITCH) <= x[1]
               and y[0] <= -sin(2*s*PITCH) <= y[1]]
    if len(sectors) != 1:
        raise ValueError("Missing or ambiguous translation")
    return sectors[0]


def shell(p, speed, kinetic):
    v0, v1 = speed
    k0, k1 = kinetic
    if not (v0 > 0 and k1 < p*v0 and p*v1 < 2*k0 and (p+pi)*v0 > 2*k1):
        raise ValueError("Unresolved momentum lift or inadmissible speed")
    return [p*p/k1-p/v0, p*p/k0-p/v1]


def infer(bank):
    a, b = [acos(x) for x in reversed(decode(bank["clock"], 0.))]
    rest = bank["rest"]
    if label(rest) != 0:
        raise ValueError("Wrong central sector")
    result = inertia(rest, (a, b))
    result["rest_current_per_gain"] = [-x for x in reversed(decode(rest["step"][1]))]
    result["travelling"] = []
    for arm in bank["moving"]:
        direction = label(arm)
        lo, hi = sorted(-direction*v for v in decode(arm["step"][1]))
        speed = [a*lo, b*hi]
        first, held = energy(arm["fringes"])
        required = shell(PITCH, speed, first)
        result["travelling"].append(dict(direction=direction, speed=speed, kinetic=first,
                                          held=held, required_inertia=required))
    if sorted(x["direction"] for x in result["travelling"]) != [-1, 1]:
        raise ValueError("Both opposite comparisons are required")
    return result


def run():
    data = dict(source=source(), seed=SEED, trials=ATTEMPTS)
    for name, gain in (("unit", 1.), ("half", .5)):
        records = acquire(gain)
        data[name] = dict(records=records, result=infer(records))
    return data


if __name__ == "__main__":
    print(json.dumps(run(), allow_nan=False, indent=2))
