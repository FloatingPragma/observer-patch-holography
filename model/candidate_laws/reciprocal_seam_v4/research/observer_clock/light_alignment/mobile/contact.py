"""Predict the response to a new parked charge with only the old contact prices."""

from dataclasses import replace
import json

import numpy as np

from ..joint_price import bath, ground, reading, supplier
from . import purchases as bu


GAP = .04
SEED = 12071812


def susceptibility(flat, active, difference):
    """Enclose the even response coefficient using the reference detuning."""
    low, high = difference/2
    if not 0 < low <= high < GAP:
        raise ValueError("Need a resolved reference bias smaller than the gap")
    small = flat[0]+low-active[1]
    large = flat[1]+high-active[0]
    if small <= 0:
        raise ValueError("Reference did not resolve curvature")
    ratio = (high/GAP)**2
    return np.array([small*(1-ratio)/high**2, large*(1+ratio)/low**2])


def predict(flat, response, difference):
    """The sign of the voltage bias can change when the partner moves."""
    low, high = difference/2
    a = 0. if low <= 0 <= high else min(abs(low), abs(high))
    b = max(abs(low), abs(high))
    if not low <= high or b >= GAP:
        raise ValueError("Contact detuning outside the tested branch")
    ratio = (b/GAP)**2
    return np.array([flat[0]+low-response[1]*b*b/(1-ratio),
                     flat[1]+high-response[0]*a*a/(1+ratio)])


def shift(booking, bias):
    return replace(booking, static=np.array([0., bias]))


def calibration(booking):
    """The old opposite root remains the reference in both calibration tests."""
    held = []
    for value in booking.static:
        held.append(np.array(supplier.scan(value, value, value+1/20, bu.WEIGHT**4)["price"]))
    original = ground.solve(booking, 10, 5)
    old = supplier.bank(original)
    active = np.array(old["price"])
    # Raise each known static price to the same level within its receipt.
    bias = np.diff(booking.static).item()-(held[1][0]-held[0][0])
    balanced = ground.solve(shift(booking, bias), 10, 5)
    receipt = supplier.bank(balanced)
    if min(old["success_floor"], receipt["success_floor"]) < .95:
        raise ValueError("Insufficient calibration weight")
    width = max(v[1]-v[0] for v in held)
    flat = np.array(receipt["price"])+np.array([-width, width])
    if bath.threshold(shift(booking, 0.))-flat[1] < GAP:
        raise ValueError("Unresolved field gap")
    response = susceptibility(flat, active, held[1]-held[0][::-1])
    return flat, response


def check(booking, delta, radius, rng):
    line = ground.solve(shift(booking, delta), 10, 5)
    gap = line.second_floor-line.energy-2*radius
    if gap <= 0:
        raise ValueError("Unresolved stationary line")
    low, high = line.energy-line.loss-radius, line.energy+radius
    weight = supplier.bank(line)["success_floor"]-2*radius/gap
    cash = supplier.scan(low, high, line.second_floor-radius, weight)
    phase = weight*(1-high/supplier.WIDTH)**2
    count = reading.count_ranges(phase, (high+low)/2, (high-low)/2, rng)
    return dict(debit=cash["price"], weight=cash["success_floor"],
                clock=reading.read_counts(count).tolist())


def compare(data):
    field = bath.field()
    rng = np.random.default_rng(SEED)
    results = []
    for i, (x, y) in enumerate(bath.LINKS):
        booking = bath.booking(field, (i,))
        flat, response = calibration(booking)
        runs = []
        for park in data.parks:
            held = data.held[park]
            source = np.asarray(held[x])*supplier.BIN
            target = np.asarray(held[y])*supplier.BIN
            bias = target-source[::-1]
            lift = source[0]-target[0]
            raw = predict(flat, response, bias)
            balanced = predict(flat, response, bias+lift)
            # Only the forward simulation below can use the calibrated chart witnesses.
            p = data.verified[park]
            lo = p[y][0]-p[x][1]
            hi = p[y][1]-p[x][0]
            scale = bath.CHI/bu.SCALE**2
            delta = (lo+hi)*scale/2
            radius = (hi-lo)*scale/2
            runs.append(dict(park=park, bias=bias.tolist(), raw=raw.tolist(),
                             balanced=balanced.tolist(), chart_radius=radius,
                             first=check(booking, delta, radius, rng),
                             second=check(booking, delta+lift, radius, rng)))
        results.append(dict(link=[x, y], flat=flat.tolist(), response=response.tolist(),
                            tests=runs))
    return dict(manifest_sha256=bath.source.waves.step.PIN, seed=SEED, banks=results)


if __name__ == "__main__":
    print(json.dumps(compare(bu.acquire()), indent=2, allow_nan=False))
