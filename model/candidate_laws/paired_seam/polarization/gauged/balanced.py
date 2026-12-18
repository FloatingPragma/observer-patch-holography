"""Neutral releases using Phase Ledger's five-slot charges, without a stationary source."""

from math import hypot, isfinite, sqrt

import numpy as np

from ....phase_ledger.law import MODE_CHARGE_THIRDS, charge_thirds_of
from ...reader import Band
from ..law import Law, hopping
from ..prepare import agree, gate_bound
from ..selection import transport_bounds
from .echo import clock, elapsed, instrument, signed, tilt_band
from .flight import predict
from .law import Gauge, certificate, charges
from .mobile import cluster, isolation


# Paired Seam lists the charged weak slot first. Its hole has the Phase Ledger slot charge.
LEDGER_ORDER = (0, 1, 2, 4, 3)
BALANCED = Gauge("electric", kappa=.00001, beta=128.)
TILT = 5e-7
RADIUS = 1e-12
RAMP = 16384
TURNS = 80


def charge_word():
    vector = tuple(-MODE_CHARGE_THIRDS[j] for j in LEDGER_ORDER)
    word = sum(1 << j for j in LEDGER_ORDER[:4])
    if vector != charges(BALANCED.branch) or charge_thirds_of(word) != 0:
        raise ValueError("The four-slot pulse no longer matches the Phase Ledger charge comparison")
    return word


def calibration(meter, mass):
    """Enclose all intervals returned by the local tilt reader in this preparation."""
    duration = elapsed(clock(TILT), 2*RADIUS)
    low, high = tilt_band(mass, meter, TILT)
    return Band(signed(low, 2*RADIUS, duration, meter).low,
                signed(high, 2*RADIUS, duration, meter).high)


def kinetic_witness(t, b, iterations=384):
    """Upper bound on the smallest squared kinetic eigenvalue by a trial vector."""
    v = np.zeros(t.shape[0], complex)
    v[0] = 1.
    for _ in range(iterations):
        v -= t @ (t @ v) / b
        v /= np.linalg.norm(v)
    return float(np.linalg.norm(t @ v)**2 / np.linalg.norm(v)**2 + 1e-10)


def bounds(g, t, gauge, gate, calibrations):
    """Preparation and spectral bounds, independent of the receiving appointment."""
    if gauge.branch != "electric":
        raise ValueError("Need the electric-axis charge assignment")
    word = charge_word()
    law = Law()
    info = transport_bounds(t)
    b = info.norm_squared
    r = certificate(g).magnitude
    motion = isolation(g, gauge)
    sea = motion.ground
    nu = motion.coupling
    weak = law.blocks()["weak"][0]*r
    colour = law.blocks()["colour"][0]*r
    cw = sqrt(colour**2+b)-colour
    ww = sqrt(weak**2+b)-weak
    pair = cluster((2*g["n"])**2, sea.separation - 2*cw, nu)
    span = 3*cw + ww
    four = cluster((2*g["n"])**4, sea.separation - span, nu)
    height = motion.loop_floor - motion.flat_shift
    kinetic = kinetic_witness(t, b)
    minimum, ramp = {}, {}
    for name, (strength, copies) in law.blocks().items():
        mass = strength*r
        observed = calibrations[name]
        if not observed.low <= mass <= observed.high:
            raise ValueError("Measured mixing excludes the prepared sector")
        minimum[name] = Band(observed.low, hypot(observed.high, sqrt(kinetic)))
        ramp[name] = gate_bound(info, mass, copies, gate, RAMP)
    missed = sum(e.missed_weight for e in ramp.values())
    cost = minimum["weak"] + minimum["colour"].scale(3)
    # Both neutral sectors sample exactly the same free colour minimum.
    excess = Band(-four.energy_error-sea.energy_error/2, 1.5*pair.energy_error)
    weak_cost = minimum["weak"] + excess
    anchored_difference = Band(-four.energy_error-1.5*sea.energy_error,
                               1.5*pair.energy_error+motion.removed.energy_error)
    root, depth = agree(g)
    return {
        "gauge": gauge, "ledger_word": word, "receiver_residues": charges(gauge.branch),
        "sign_source": root, "message_depth": depth, "ramp_gates": RAMP,
        "clock_gate": gate, "mixing": calibrations, "kinetic_square_upper": kinetic,
        "four": four, "pair": pair, "success": 1/16,
        "missed_band_after_success": four.missed(2*sqrt(missed)),
        "four_threshold": cost+Band(-four.energy_error, sea.energy_error),
        "pair_threshold": minimum["colour"].scale(2)+Band(-pair.energy_error, sea.energy_error),
        "four_minus_three_half_pairs": weak_cost,
        "minus_same_price_anchored_threshold": anchored_difference,
        "sea": sea, "coupling": nu, "ramp": ramp, "norm_squared": b,
        "curved_separations": (height, height-span),
    }


def curved_error(height, coupling, distance, duration):
    """Finite-time bound through the nonzero-curl subspace alone."""
    if not (all(map(isfinite, (height, coupling, distance, duration)))
            and height > 0 and min(coupling, distance, duration) >= 0):
        raise ValueError("Need a separated curved sector and finite bounds")
    x = coupling*duration
    first = 2*coupling/height
    out = min(x, first + distance*x + x**3/6)
    back = min(x*x/2, first*x + distance*x*x/2 + x**4/24)
    return min(4., 4*back + 2*out**2)


def forecast(t, setup, duration, homes, *, refine=False):
    """Forecast independently of the method that supplied the duration interval."""
    nu = setup["coupling"]
    ramp = setup["ramp"]
    b = setup["norm_squared"]
    missed = sum(e.missed_weight for e in ramp.values())
    base = setup["sea"].receiving_error(nu, sqrt(2*missed), duration.high)
    signal = setup["four"].receiving_error(nu, 2*sqrt(missed), duration.high)
    if refine:
        sea_height, signal_height = setup["curved_separations"]
        base = min(base, curved_error(sea_height, nu, sqrt(2*missed), duration.high))
        signal = min(signal, curved_error(signal_height, nu, 2*sqrt(missed), duration.high))
    records = {x: {} for x in homes}
    for name, measured in setup["mixing"].items():
        before = predict(t, b, measured, Band(0, 0))
        after = predict(t, b, measured, duration)
        err = 2*sqrt(2)*ramp[name].projector
        full = err+base+signal
        for home, row in records.items():
            row[name] = {
                "initial": before[home]+Band(-err, err),
                "later": after[home]+Band(-full, full),
            }
    for row in records.values():
        row["colour_minus_weak"] = row["colour"]["later"] - row["weak"]["later"]
    return {"electric_count_error": base+signal, "receivers": records}


def release(g, gauge=BALANCED):
    """Independent preparations, first weak and three colour removals in a single pulse."""
    t = hopping(g)
    first = int(g["nb"][0, 0])
    second = int(g["nb"][first, (g["back"][0, 0]+1) % 3])
    meter = instrument(t, 0, 18, 0, first)
    gate = elapsed(clock(.1), 2*RADIUS)
    duration = gate.scale(TURNS)
    r = certificate(g).magnitude
    measured = {k: calibration(meter, v[0]*r) for k, v in Law().blocks().items()}
    setup = bounds(g, t, gauge, gate, measured)
    result = forecast(t, setup, duration, (0, first, second))
    for name in ("sea", "coupling", "ramp", "norm_squared", "curved_separations"):
        del setup[name]
    return dict(setup, **result, elapsed=duration, turns=TURNS, tilt_gate=TILT, radius=RADIUS)
