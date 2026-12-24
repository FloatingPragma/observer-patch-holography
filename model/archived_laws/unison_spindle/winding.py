"""What if the hand makes whole turns between the recorded measurements?"""
import json
from math import asinh, atan, comb, hypot, log, pi, sin, sqrt

import numpy as np
from scipy.optimize import brentq

from . import clock, compress, radar, seal, shell, spacing
from .clock import HERE

SLOTS = 20
ORDERS = (30, 60)


def fibonacci(n):
    a, b = 0, 1
    for _ in range(n):
        a, b = b, a+b
    return a


def plan(info):
    """Work only from the delivered contact order, corners and neighbourhoods."""
    mesh = spacing.reader.layout(info)
    last = np.zeros(mesh.n, int)
    depth = np.zeros(len(mesh.pair), int)
    appointments = np.zeros((mesh.n, 3), int)
    for group in mesh.visits:
        a, b = mesh.pair[group].T
        depth[group] = np.maximum(last[a], last[b])+1
        last[a] = last[b] = depth[group]
        appointments[a, mesh.slot[group, 0]] = 2+depth[group]
        appointments[b, mesh.slot[group, 1]] = 2+depth[group]
    if (appointments.min() < 3 or appointments.max() > 17
            or np.min(np.diff(appointments, axis=1)) < 1):
        raise ValueError('bad timing')
    legs = np.column_stack([np.zeros(mesh.n, int), appointments, np.full(mesh.n, SLOTS)])
    # Time to exchange the approval bits comes after the last possible change.
    bound = spacing.sphere._flood(info['neighbors'])['latest_seal_version']
    if bound != radar.seal_clock.distances(info['neighbors']).max():
        raise ValueError('different consent diameter')
    owners = radar.phase_copies.holders(mesh)[0]
    if not np.array_equal(owners.sum(1), np.bincount(np.array(info['faces']).ravel())):
        raise ValueError('missing corner reports')
    return legs, int(bound)


def itinerary(size, legs, rounds, n):
    turns = fibonacci(n)
    if turns % SLOTS or n % 2 or fibonacci(n+2) % 2 != 1:
        raise ValueError('wrong parity')
    # Work in units of the horizon radius, without subtracting long durations.
    k = shell.KAPPA + 4*pi*pi*turns/log(3)
    a = sqrt(size*6*sqrt(3)/(16*pi))
    z = k*a
    chi, lapse = asinh(z), 1/hypot(1, z)
    slot = k/SLOTS
    if slot/rounds <= 2*chi:
        raise ValueError('insufficient room for consent')
    profiles = {}
    for start, end in sorted(set(zip(legs[:, :-1].flat, legs[:, 1:].flat))):
        first = int(start == 0)
        fraction = int(end-start)/SLOTS
        # u = sqrt(1/v^2-1), v the radial optical speed. Subtract the
        # proper time for stationary waiting over the entire interval.
        target = (first-fraction)*shell.KAPPA*lapse

        def surplus(u):
            return 2*atan(z)*u-2*chi*lapse*hypot(1, u)-target

        if not surplus(0) < 0 < surplus(.001):
            raise ValueError('no timelike bracket')
        u = brentq(surplus, 0., .001, xtol=1.e-30)
        span = 2*chi*hypot(1, u)
        wait = fraction*k-span
        slow = u*u/(hypot(1, u)*(hypot(1, u)+1))
        if wait <= 0 or slow <= 0 or abs(surplus(u)) > 1.e-12*lapse:
            raise ArithmeticError('failed route')
        profiles[f'{start}-{end}'] = dict(u=u, one_minus_speed=slow,
            whole_turns=int(end-start)*(turns//SLOTS), opening=first,
            wait=wait, radial_duration=span)
    return dict(turns=turns, kappa=k, radius=a, lapse=lapse,
                central_return=2*chi/k, consent_slack=slot/rounds-2*chi,
                profiles=profiles)


def slip(n):
    # rho F_n = F_(n+2) - phi^(-n) for even n.
    return -2*pi*((sqrt(5)-1)/2)**n


def halfway(n):
    # Even home, freshly reset, no pulses, one NEW measurement before a full turn.
    axis = clock.AXIS[0, 0]
    triplet = axis + (1-axis)*np.exp(-.5j*clock.LOW)
    doublet = np.exp(-.5j*clock.LOW*clock.RHO)
    if n:
        doublet *= -np.exp(-.5j*slip(n))
    return float(abs((triplet+doublet)/2)**2)


def gate():
    """Design only. Uniform proper-time fraction, independent of the hand."""
    a = clock.AXIS[0, 0]
    b = 1-a
    terms = [(a*b, 1), (a, clock.RHO), (b, clock.RHO-1)]
    base = (1+a*a+b*b)/4
    ordinary = base+sum(c*sin(f*clock.LOW)/(2*f*clock.LOW) for c, f in terms)
    upper = base+sum(c/(4*pi*f) for c, f in terms)

    def tail(p, selected):
        return sum(comb(32, k)*p**k*(1-p)**(32-k) for k in selected)

    return dict(ordinary=ordinary, fast_upper=upper, false_fast=tail(ordinary, range(22)),
                false_ordinary_upper=tail(upper, range(22, 33)))


def report(key, record):
    info, tape, signs, receipts = spacing.receive(HERE/'records'/key)
    if receipts != record['receipts']:
        raise ValueError('unmatched receipt')
    legs, rounds = plan(info)
    dates = {str(n): itinerary(len(legs), legs, rounds, n) for n in ORDERS}
    # The compression test charges only active periods. A winding slips
    # during the subsequent stationary waits as well, up to each private seal.
    ages = compress.ages(info, signs)
    last, _, delays = seal.read(key, record)
    ages[-len(delays):] += delays
    squares = int(ages@ages)
    # Conditional probabilities on a bounded active prefix and on the seals.
    obs = clock.observations(key, receipts)
    for name, reading in dates.items():
        delta = slip(int(name))

        def loss(data):
            return (clock.score(data, clock.LOW, clock.LOW*clock.RHO)
                    -clock.score(data, clock.LOW, clock.LOW*clock.RHO+delta))

        # The relative phase acts on the doublet only. The squared
        # overlap of two rays is at least cos(age*delta/2)^2.
        reading.update(phase_error=delta, active_loss=loss(obs), own_seal_loss=loss(last[:1]),
                       seals_loss=loss(last), tv_upper=abs(delta)*sqrt(squares)/2,
                       halfway_plus=halfway(int(name)))
    return dict(receivers=[r['receiver'] for r in receipts], active_writes=len(signs),
                hand_paths=len(legs), last_contact=int(legs[:, -2].max()),
                consent_rounds=rounds, signs_in_score=len(obs), all_active_signs=len(ages)-len(legs),
                squared_ages=squares, ordinary_halfway_plus=halfway(0), models=dates)


def main():
    manifest = json.loads((HERE/'manifest.json').read_bytes())
    output = {k: report(k, v) for k, v in manifest.items()}
    for k, v in output.items():
        m = v['models']['30']
        print(k, v['squared_ages'], m['active_loss'], m['seals_loss'], m['tv_upper'])
    (HERE/'winding.json').write_text(json.dumps(output, indent=2, allow_nan=False)+'\n')
    print('Prediction for a new gate', gate())


if __name__ == '__main__':
    main()
