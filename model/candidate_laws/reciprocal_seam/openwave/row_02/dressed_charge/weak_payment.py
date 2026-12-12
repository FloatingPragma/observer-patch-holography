"""Identify a common payment by reversing two independently timed field stores."""

from cmath import phase
from fractions import Fraction as F
from hashlib import sha256
import json
from math import log, sin, sqrt
from pathlib import Path

import numpy as np

from ...row_26.catalogue_source.transfer.support.static.beat import read as beat
from ...row_26.catalogue_source.transfer.support.static.pilot import read as pilot
from . import weak_stores as opening

OUT = Path(__file__).with_suffix(".json")
COUNTS = (0, 1, 7, 18)
TRIALS = 2**24
SEED = 79044661258206


def calibrate():
    """Recover the gap independently of the charged station or payment settings."""
    source = {}
    for meter, name in ((beat, "beat"), (pilot, "pilot")):
        raw = (meter.HERE/"readings.json").read_bytes()
        assert json.loads(raw) == json.loads(json.dumps(meter.run()))
        source[name+"_sha256"] = sha256(raw).hexdigest()
    data = json.loads((beat.HERE/"readings.json").read_bytes())
    transfer = json.loads((pilot.HERE/"readings.json").read_bytes())
    main, = [c for c in data["contacts"] if c["exchanges"] == 6]
    assert main["contacts"] == transfer["ordered_swaps"]
    assert transfer["manifest_sha256"] == data["manifest_sha256"] == opening.birth.pair.native.l.MANIFEST
    pilot_gap = F(transfer["predicted"])
    # The complete order correlation uses its own clock and input charges.
    banks = main["calibrations"][0]["banks"]
    g0, g18 = (beat.decode(banks[data["counts"].index(n)], 6) for n in (0, 18))
    gap = -phase(g18/g0)/6
    assert abs(gap-float(pilot_gap)) < 2e-9
    return dict(**source, contacts=main["contacts"], pilot=str(pilot_gap),
                from_phase=round(gap, 12))


def exchanges():
    """In the low/high sector a six-contact reversal is the dressed X."""
    eye = np.eye(2)
    x = eye[::-1]
    return np.kron(x, x), np.kron(eye, eye)


def population(case, term):
    # Return all prepared alternatives, including any external coin. In LH
    # the donor's store is low, the receiver's high. HH and LL are not used.
    if case == "none":
        return [(1., 1, False)]
    if case == "all":
        return [(1., 1, True)]
    if case == "half":
        return [(.5, 1, True), (.5, 1, False)]
    if case == "coin":
        return [(1., 1, term % 2 == 1)]
    if case == "reverse":
        return [(1., 2, True)]
    if case == "balanced":
        return [(.5, 1, True), (.5, 2, True)]
    raise ValueError(case)


def orders(case, term, n, clocks, work, *, gain=1):
    """Compare service before the wait to service after the wait on each bank."""
    a, h = clocks
    step = np.diag(np.exp(-1j*n*float(work)*gain*np.array([0, h, a, a+h])/3))
    flip, idle = exchanges()
    z = 0j
    for p, start, pay in population(case, term):
        operation = flip if pay else idle
        early = step @ operation[:, start]
        late = operation @ step[:, start]
        z += p*np.vdot(early, late)
    return z


def selector(rng, signals):
    """One commission per timing and quadrature, retaining every native term."""
    samples = {}
    for name, vec in (("x", signals.real), ("y", signals.imag)):
        p = [(1 + sign*x)/8 for x in vec for sign in (1, -1)]
        samples[name] = rng.multinomial(TRIALS, p).reshape(4, 2).tolist()
    return samples


def read(samples, term):
    def contrast(column):
        u, v = samples[column][term]
        if u+v == 0:
            raise ValueError("Missing conditional counts")
        return (u-v)/(u+v)

    return complex(contrast("x"), contrast("y"))


def estimate(samples, term, work):
    """Estimate the signed payment and probability of a transfer, without fitting."""
    z = read(samples, term)
    angle = float(work)*6
    return (float(work)*z.imag/sin(angle), (1-z.real)/(1-np.cos(angle)))


def run():
    if not __debug__:
        raise RuntimeError("Run the observer checks with assertions enabled")
    reference = calibrate()
    raw = opening.OUT.read_bytes()
    receipt = json.loads(raw)
    assert receipt == opening.run()
    q = F(reference["pilot"])
    assert q == F(1, 6)
    rng = np.random.default_rng(SEED)
    controls = {}
    trials = []
    min_n = TRIALS
    clocks = {"A": (1, 0), "H": (0, 1), "both": (1, 1)}
    for case in ("none", "all", "half", "coin", "reverse", "balanced"):
        for clock, choice in clocks.items():
            for n in COUNTS:
                vec = np.array([orders(case, j, n, choice, q) for j in range(4)])
                if clock == "both" or n == 0:
                    np.testing.assert_allclose(vec, 1, atol=1e-14)
                if n != 18:
                    continue
                sample = selector(rng, vec)
                min_n = min(min_n, *(sum(t) for basis in sample.values() for t in basis))
                prices, rates = zip(*(estimate(sample, j, q) for j in range(4)), strict=True)
                trials.append(dict(case=case, clock=clock, counts=sample,
                                   work=[round(x, 9) for x in prices],
                                   transferred=[round(float(x), 9) for x in rates]))
        controls[case] = [round(orders(case, j, 7, (0, 1), q).imag, 12) for j in range(4)]
    comparisons = len(trials)*4*2
    radius = sqrt(2*log(2*comparisons/.01)/min_n)
    return dict(source=receipt["source"], crossing_sha256=sha256(raw).hexdigest(),
                calibration=reference, seed=SEED, trials=TRIALS, counts=18,
                term_order=receipt["term_order"], records=trials, h_sine_at_seven=controls,
                minimum_sample=min_n, simultaneous_99=dict(
                    work=round(radius*float(q)/sin(1), 10),
                    transferred=round(float(radius/(1-np.cos(1))), 10)),
                scope="Supplied two-store support and reference shutters on replicas.",
                lower_price=None)


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
