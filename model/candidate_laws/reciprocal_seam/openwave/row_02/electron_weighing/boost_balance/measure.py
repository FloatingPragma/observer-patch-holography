"""Reconstruct the initial inverse impulse response from blinded exchange and current counts."""

import argparse
from fractions import Fraction
from hashlib import sha256
import json
from math import asin, log, pi, sqrt
from pathlib import Path
import subprocess

import numpy as np

from .. import companion, inertia


HERE = Path(__file__).resolve().parent
SEED = 490227
ATTEMPTS = 2**29
TICKETS = companion.RECOIL_TICKETS
# 14 main signs, 6 staggered signs, 4 probe signs, 6 changed-law signs and 4 clocks.
MEANS = 34
LOG_BOUND = log(2*MEANS/.01)
ALLOWANCE = 1e-8


def meter_tickets(n, ground, turn, axis, random_stagger=False):
    """Joint address and pointer. The field word on a crossed seam moves with the tag."""
    phases = np.exp(2j*pi*turn*(n % 10)/10)
    state = ground*phases
    left, right = np.r_[0., state], np.r_[state, 0.]
    starts = np.arange(n[0]-1, n[-1]+1) % 10
    analyzer = 1. if axis == "x" else -1j
    if axis not in ("x", "y"):
        raise ValueError("Unknown analyzer")
    probabilities = []
    for r in range(10):
        a, b = left[starts == r], right[starts == r]
        for sign in (1, -1):
            value = np.linalg.norm(a + sign*analyzer*b)**2
            if random_stagger:
                value = (value + np.linalg.norm(a - sign*analyzer*b)**2)/2
            probabilities.append(value/4)
    tickets = np.rint(np.array(probabilities)*TICKETS).astype(np.int64)
    tickets[tickets.argmax()] += TICKETS-int(tickets.sum())
    assert tickets.min() >= 0
    return tickets


def acquire(n, ground, turn, axis, stagger, rng):
    births = int(rng.binomial(ATTEMPTS, .5))
    passed = int(rng.binomial(births, ground[n == 0].item()**2))
    ticket = meter_tickets(n, ground, turn, axis, stagger)
    pairs = rng.multinomial(passed, ticket/TICKETS).reshape(10, 2)
    return dict(other_birth=ATTEMPTS-births, filter_refused=births-passed, bond_plus_minus=pairs.tolist())


def mean_interval(observation):
    pairs = np.asarray(observation["bond_plus_minus"])
    if pairs.shape != (10, 2) or pairs.dtype.kind not in "iu" or np.any(pairs < 0):
        raise ValueError("Expected ten nonnegative address-sign count pairs")
    count = int(pairs.sum())
    if "other_birth" in observation or "filter_refused" in observation:
        losses = [observation.get(k) for k in ("other_birth","filter_refused")]
        if any(type(n) is not int or n<0 for n in losses) or count+sum(losses)!=ATTEMPTS:
            raise ValueError("Incomplete commissioned birth or filter records")
    if not count:
        return (-1., 1.)
    mean = float(pairs[:,0].sum()-pairs[:,1].sum())/count
    error = sqrt(2*LOG_BOUND/count) + ALLOWANCE
    return max(-1, mean-error), min(1, mean+error)


def difference(a, b):
    return a[0]-b[1], a[1]-b[0]


def average(a, b):
    return (a[0]+b[0])/2, (a[1]+b[1])/2


def multiply(a, b):
    terms = [v*w for v in a for w in b]
    return min(terms), max(terms)


def square(a):
    low = 0. if a[0] <= 0 <= a[1] else min(x*x for x in a)
    return low, max(x*x for x in a)


def angle(cal):
    passed, total = cal["transfers"], cal["attempts"]
    if not (0 <= passed <= total and total > 0):
        raise ValueError("Invalid clock counters")
    error = sqrt(LOG_BOUND/(2*total)) + ALLOWANCE
    return tuple(2*asin(sqrt(np.clip(passed/total + s*error, 0., 1.))) for s in (-1, 1))


def exchange_gain(clocks):
    ref, target = angle(clocks["neutral"]), angle(clocks["charged"])
    if ref[0] <= 0 or target[0] <= 0:
        return None
    return target[0]/ref[1], target[1]/ref[0]


def read_pair(idle, pair):
    """The anonymous forward/inverse buttons carry no numerical turn information."""
    x_forward, x_inverse = [mean_interval(row["x"]) for row in pair]
    y_forward, y_inverse = [mean_interval(row["y"]) for row in pair]
    cosine = average(x_forward, x_inverse)
    work = difference(mean_interval(idle["x"]), cosine)
    speed = tuple(v/2 for v in difference(y_forward, y_inverse))
    return work, speed, cosine


def inverse_response(work, velocity):
    """Infer C=(w^2+s^2)/(2w) for a resolved positive-work pair."""
    if work[0] <= 0:
        return None
    w2, s2 = square(work), square(velocity)
    return (w2[0]+s2[0])/(2*work[1]), (w2[1]+s2[1])/(2*work[0])


def forecast_squared(response, work):
    if response is None:
        return None
    cross = tuple(2*v for v in multiply(response, work))
    return difference(cross, square(work))


def reduce_banks(panel, clocks, *, expected_holdouts=2):
    """Use only the comparisons, independent clock counters and role of each pair."""
    if len(panel["held"]) != expected_holdouts:
        raise ValueError("Held-out pairs do not match the commissioned count")
    gain = exchange_gain(clocks)
    idle = panel["idle"]
    work, speed, cosine = read_pair(idle, panel["train"])
    band = inverse_response(work, speed)
    if work[1] < 0 or (band and band[0] > 1):
        status = "incompatible with stationary positive exchange response"
        band = None
    elif band:
        band = (band[0], min(band[1], 1.))
        status = "positive finite response" if gain else "unresolved"
    else:
        status = "unresolved"
    def results(w, s):
        return dict(normalized_work=inertia.bounds(w), normalized_velocity=inertia.bounds(s),
                    work=inertia.bounds(multiply(gain,w)) if gain else None,
                    velocity=inertia.bounds(multiply(gain,s)) if gain else None)
    held = []
    for pair in panel["held"]:
        held_work, held_speed, held_cosine = read_pair(idle, pair)
        forecast = forecast_squared(band, held_work)
        observed = square(held_speed)
        # Blinding the pulse leaves its sine sign undetermined. Test both
        # possible orientations against BOTH uncombined held terminal banks.
        directions = []
        raw_signs = [mean_interval(row["y"]) for row in pair]
        if forecast is not None and forecast[1] >= 0:
            magnitude = (sqrt(max(0.,forecast[0])),sqrt(forecast[1]))
            inverse = (-magnitude[1],-magnitude[0])
            for label,signs in (("forward positive",(magnitude,inverse)),("forward negative",(inverse,magnitude))):
                if all(inertia.compare_held(s,t)=="overlap" for s,t in zip(signs,raw_signs,strict=True)):
                    directions.append(label)
        held.append(dict(**results(held_work, held_speed), predicted_normalized_speed_squared=inertia.bounds(forecast),
                         measured_normalized_speed_squared=inertia.bounds(observed),
                         comparison=inertia.compare_held(forecast, observed),
                         separate_forward_inverse_current=[inertia.bounds(s) for s in raw_signs],
                         compatible_held_orientations=directions if forecast is not None else None,
                         work_above_training=inertia.bounds(multiply(gain, difference(cosine,held_cosine)))
                         if gain else None))
    idle_velocity = mean_interval(idle["y"])
    if not idle_velocity[0] <= 0 <= idle_velocity[1]:
        status = "idle current incompatible with a stationary preparation"
    elif band and any(
        check["comparison"] != "overlap" or not check["compatible_held_orientations"]
        for check in held
    ):
        status = "held forecast rejected"
    a = multiply(gain, band) if status == "positive finite response" else None
    mass = (1/a[1], 1/a[0]) if a and a[0] > 0 else None
    return dict(idle_velocity=inertia.bounds(idle_velocity),
                exchange_gain=inertia.bounds(gain), training=results(work, speed),
                inverse_impulse_mass=inertia.bounds(a), impulse_mass=inertia.bounds(mass),
                status=status, held=held)


def probe_changes(probes, clocks):
    """Signed response to exactly the same forward/backward probe buttons."""
    gain = exchange_gain(clocks)
    if gain is None:
        return [None for _ in probes]
    responses = []
    for forward, inverse in probes:
        signed = difference(mean_interval(forward), mean_interval(inverse))
        responses.append(inertia.bounds(multiply(gain, tuple(x/2 for x in signed))))
    return responses


def source():
    booked = inertia.source()
    raw = (HERE.parent/"native.json").read_bytes().replace(b"\r\n", b"\n")
    native_digest = sha256(raw).hexdigest()
    assert native_digest == "e7e138811385dd91e69127a1445d51694f5d4429a7cd6f0890d2605137b337c0"
    native = json.loads(raw)
    assert list(booked["ring"]) == native["target_ring"]
    assert booked["manifest_sha256"] == native["manifest_sha256"]
    return dict(release=native["release"], run=native["run"], manifest_sha256=native["manifest_sha256"],
                collider_commit=native["collider_commit"], native_receipt_sha256=native_digest, birth=native["birth"]["owners"],
                dressed_rim=native["target_ring"], neutral_clock=booked["clock"])


def run(collider=None):
    binding = source()
    n, eigenvalues, ground, odd = inertia.modes(field_gain=.5)
    inertia.certify_modes(n, eigenvalues, ground, odd, Fraction(1, 2))
    if collider:
        payload = dict(n=n.tolist(), ground=ground.tolist(),
                       ground_potential=[str(inertia.lines.potential(int(i))/2) for i in n],
                       panels=[dict(k=k, axis=axis, tickets=meter_tickets(n,ground,k,axis).tolist())
                               for k in (0,1,-1,2,-2,3,4,-4,5) for axis in ("x","y")])
        subprocess.run(["node", str(HERE/"native.mjs"), str(collider)],
                       input=json.dumps(payload), text=True, check=True)
    rng = np.random.Generator(np.random.PCG64(SEED))
    def clock_pair(charged_gain):
        return {key: dict(attempts=ATTEMPTS, transfers=int(rng.binomial(ATTEMPTS, np.sin(.7*gain)**2)))
                for key, gain in (("neutral",1.),("charged",charged_gain))}
    clocks = clock_pair(1.)
    def setting(turn, stagger):
        return {axis: acquire(n, ground, turn, axis, stagger, rng) for axis in ("x", "y")}
    def pair(turn, stagger):
        return [setting(turn, stagger), setting(-turn, stagger)]
    panels = {}
    for key, stagger in (("coherent",False), ("random_stagger",True)):
        panel = dict(idle=setting(0,stagger), train=pair(1,stagger),
                     held=[pair(k,stagger) for k in (2,4)] if not stagger else [])
        scale = reduce_banks(panel, clocks, expected_holdouts=0 if stagger else 2)
        panels[key] = dict(counters=panel, scale=scale)
    # On fresh copies of the indistinguishable velocity preparations apply a
    # single, common forward/inverse increment. The site phases compose exactly.
    probes = [[acquire(n,ground,k+step,"y",False,rng) for step in (1,-1)] for k in (1,4)]
    # Halve every charged-empty odd exchange projector and the electric energy.
    # On this frozen rim H changes to H/2 up to constants. The same lowest
    # eigenvector therefore supplies the authorized filter on this release.
    alternate_clocks = clock_pair(.5)
    alternate = dict(idle=setting(0,False), train=pair(1,False), held=[])
    return dict(source=binding, preparation="Lowest real c4 line of the strict negative birth on the commissioned ten-owner rim",
                seed=SEED, attempts_per_axis=ATTEMPTS, ticket_denominator=TICKETS,
                signed_bins=dict(train=[1,-1],held=[[2,-2],[4,-4]]),
                family_coverage_lower=.99, number_of_means=MEANS, per_mean_numerical_allowance=ALLOWANCE,
                matched_dimer_clocks=clocks, panels=panels, additional_probe_bins=[1,-1],
                probe_starts=[1,4], probe_current_counters=probes,
                probe_half_current_difference=probe_changes(probes,clocks),
                changed_law=dict(charged_empty_odd_projector_gain="1/2", field_energy_coefficient="1/72",
                                 matched_dimer_clocks=alternate_clocks, counters=alternate,
                                 scale=reduce_banks(alternate,alternate_clocks,expected_holdouts=0)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--verify", action="store_true")
    mode.add_argument("--write", action="store_true")
    parser.add_argument("--collider", type=Path)
    args = parser.parse_args()
    receipt = run(args.collider)
    path = HERE/"balance.json"
    if args.write:
        path.write_text(json.dumps(receipt, indent=2)+"\n", encoding="utf-8")
    elif json.loads(path.read_text(encoding="utf-8")) != receipt:
        raise SystemExit("Boost balance receipt differs")
