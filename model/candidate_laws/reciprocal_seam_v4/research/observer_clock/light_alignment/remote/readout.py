"""Check two remote readers against a third, retaining the changed charge law."""

import json
from math import log, sin, sqrt

import numpy as np

from ..carrier_test import flight, rest
from ..joint_price import bath, ground, supplier
from . import detector, moments, payment, slope

SHOTS = 2**18
PHASE_ERROR = sqrt(log(2*24/.004)/(2*SHOTS))
SIGNS = np.array([[1., 1., -1., -1.], [1., -1., 1., -1.], [1., -1., -1., 1.]])
SEED = 11941205


def histogram(config, y, frequencies, size, rng):
    """Illustrative counts on central probabilities. The error budget covers all labels."""
    transition = detector.transfer(config, y)
    counts = rng.multinomial(size, frequencies @ transition)
    return counts.tolist()


def charge_work(static, probs, radius):
    """Field price of the observed positions. Include the price calibration intervals."""
    intervals = np.asarray(static)
    mid = intervals.mean(axis=1)
    # A common offset has no frequency error when every activation is counted.
    error = .5*np.max(np.diff(intervals, axis=1))+abs(SIGNS @ mid) @ radius/4
    price = mid @ probs
    return np.array([price-error, price+error])


def joint(line, fields, calibration, volts, size, rng):
    if line.energy >= detector.CEILING:
        raise ValueError("Field energy outside the probe bound")
    control = [detector.settings(r["volts"], fields) for r in calibration["probes"]]
    result = moments.frequencies(line)
    prob = np.sum(line.state**2, axis=1)
    result["static"] = charge_work(calibration["static"], prob, result["widths"]).tolist()
    result["other"] = (np.array([line.energy-line.loss, line.energy])
                       -np.array(result["static"])[::-1]).tolist()
    result["field"] = (np.array(result["other"])-np.array(result["exchange"])[::-1]).tolist()
    result["activation"] = supplier.bank(line)
    # Three position signs at three sites, plus one randomly chosen exchange,
    # for each of the four stationary preparations.
    allowance = sqrt(2*log(2*40/.005)/size)
    paid = [row["price"] for row in calibration["held"]]
    total = np.asarray(paid[0])+result["activation"]["price"]
    odd = sum(np.linalg.norm(line.state-line.state[flip])**2
              for flip in line.booking.flips)/8
    counts = int(rng.binomial(size, odd))
    switch = 2*line.g*(2*counts/size+np.array([-allowance, allowance]))
    result["odd_count"] = counts
    result["stopping_work"] = (-switch[::-1]).tolist()
    reports = []
    for cfg, values in zip(control, volts, strict=True):
        counts = histogram(cfg, values, prob, size, rng)
        means = SIGNS @ counts/size
        r = allowance+2*cfg["error"]
        price = charge_work(paid, np.array(counts)/size, np.full(3, r))
        field = total-price[::-1]-switch[::-1]
        reports.append(dict(counts=counts, connected=moments.connected(means, r),
                            static=price.tolist(), field=field.tolist(), sign_error=r))
    result["reports"] = reports
    result["size"] = size
    return result


def read_tip(counts, side):
    if sum(counts) != SHOTS or min(counts) < 0:
        raise ValueError("The four answers must account for every activation")
    return float(payment.BITS[:, side] @ counts/SHOTS)


def moving(line, side, controls, volts, rng):
    """Predict the signed change at three times the drive on the third aperture."""
    start = line.state.astype(complex)
    start[1] = 0.
    first = flight.Contact(line).count(flight.Wave(start, sqrt(2)*line.angle))
    rows = []
    for i, (cfg, values) in enumerate(zip(controls, volts, strict=True)):
        multiple = 3 if i == 2 else 1
        counts, expected, rates = [], [], []
        for phase in (-multiple*rest.ANGLE, multiple*rest.ANGLE):
            if line.energy+line.g*(1-np.cos(phase)) >= detector.CEILING:
                raise ValueError("Unresolved field-energy budget")
            p, err = rest.instrument(line, first, phase)
            prob = np.zeros(4)
            prob[0] = 1-p
            prob[2-side] = p
            count = histogram(cfg, values, prob, SHOTS, rng)
            counts.append(count)
            expected.append([p-err, p+err])
            rates.append(read_tip(count, side))
        change = rates[0]-rates[1]
        radius = 2*(PHASE_ERROR+cfg["error"])
        interval = change+np.array([-radius, radius])
        ratio = (3-4*sin(rest.ANGLE)**2) if i < 2 else 1.
        rows.append(dict(counts=counts, law=expected, observed=interval.tolist(),
                         third=(interval*ratio).tolist()))
    return dict(preparation=supplier.bank(line), reports=rows)


def compare():
    calibration = payment.calibrate()
    trace = slope.trace()
    controls = [detector.settings(p["volts"]) for p in calibration["probes"]]
    data = bath.field()
    # Actual source means from a separate projection, withheld from the decoder.
    volts = data.gradient[[p["index"] for p in calibration["probes"]]]
    volts = volts @ np.column_stack((np.ones(4), payment.BITS)).T
    rng = np.random.default_rng(SEED)
    rates = []
    for rate, size in ((bath.G, 2**36), (bath.G/2, 2**43)):
        steps = 8 if rate == bath.G/2 else 7
        line = ground.solve(bath.booking(data, (0, 1)), steps, 5, rate)
        twin = ground.solve(bath.independent(data), steps, 5, rate)
        singles = [ground.solve(bath.booking(data, (i,)), 10, 5, rate) for i in range(2)]
        rates.append(dict(rate=rate, common=joint(line, 1, calibration, volts, size, rng),
                          split=joint(twin, 2, calibration, volts, size, rng),
                          weak=[moving(z, i, controls, volts, rng) for i, z in enumerate(singles)]))
    slopes = []
    for i, rate in enumerate(slope.RATES):
        prediction = slope.forecast(trace, rate)
        if i < len(rates):
            common, split = (rates[i][tag] for tag in ("common", "split"))
        else:
            common = moments.frequencies(ground.solve(bath.booking(data, (0, 1)), 7, 5, rate))
            split = moments.frequencies(ground.solve(bath.independent(data), 7, 5, rate))
        observed = np.asarray(common["connected"])-np.asarray(split["connected"])[::-1]
        slopes.append(dict(rate=rate, window=prediction, modes=slope.coefficient(data, rate),
                           observed=observed.tolist()))
    return dict(manifest_sha256=bath.source.waves.step.PIN, payment=calibration,
                receivers=controls, trials=rates, slopes=slopes)


if __name__ == "__main__":
    print(json.dumps(compare(), indent=2, allow_nan=False))
