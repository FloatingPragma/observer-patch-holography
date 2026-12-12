"""An early–late pair comparison, with and without selection of the free field."""

import argparse
import json
from math import asin, exp, log, pi, sqrt

import numpy as np

from ...row_22.relaxed_potential import FlowMinimum, SCALE
from . import fork, pair_radiation, pair_source as s

H = 1/3
SHOTS = 2**22


def connector(case):
    """Integer flow bounds on the static gradient between the two junctions."""
    i, j = s.wiring()[1].nonzero()
    edges = [(int(x), int(y)) for x, y in zip(i, j, strict=True) if x < y]
    bracket = FlowMinimum(case[0], edges).bracket(case[-1])
    return tuple(x/(4*SCALE**2) for x in bracket)


def hands(field, charged, gain, release):
    """Early arm against late. Both arms include the same loading sequence."""
    z = np.exp(-1j*H*fork.DELAYS*field.gradient)
    for active in release:
        if active:
            echo, _ = fork.encode_line(1, gain, -3 if charged else 0)
            z *= np.conj(echo/echo[0])
    raw = z * np.array([field.hand(int(n)) for n in fork.DELAYS])
    return z, raw


def counts(rng, z, accepted, success):
    """Independent signed returns and failures before obtaining the accepted counts."""
    p = (1+np.stack((np.real(z), np.imag(z)), axis=-1))/2
    rejected = rng.negative_binomial(accepted, success, p.shape)
    return rng.binomial(accepted, np.clip(p, 0, 1)), int(rejected.sum())


def one_step(data, work, work_error):
    """Recover the pair release using only the two quadratures and local work."""
    data = np.asarray(data)
    if data.shape != (2,) or np.any((data < 0) | (data > SHOTS)):
        raise ValueError("Expected one complete phase reading")
    z = complex(*(2.*data/SHOTS-1))
    # Three contacts with four choices of released ends.
    radius = 2*sqrt(log(4*12/.003)/SHOTS)
    if abs(z) <= radius:
        raise ValueError("Unresolved overlap")
    centre = -np.angle(z*np.exp(1j*H*work))/H
    half = asin(radius/abs(z))/H+work_error
    if abs(centre)+half >= pi/H:
        raise ValueError("Unresolved phase branch")
    return float(centre-half), float(centre+half)


def raw_comparison(field, work, size, rng):
    """A two-reading meter on each path link. Gaussian noise bounded by c5."""
    sigma = sqrt(2*size*40/(144*SHOTS))
    # Use the upper variance envelope, equalized by added independent noise.
    estimate = rng.normal(work, sigma)
    error = sigma*sqrt(2*log(2*3/.003))
    panels = []
    for release in ((False, False), (True, False), (False, True), (True, True)):
        _, z = hands(field, True, 1., release)
        data, failed = counts(rng, z[1], SHOTS, 1/8)
        interval = one_step(data, estimate, error)
        if not interval[0] <= .75*sum(release) <= interval[1]:
            raise ArithmeticError("Local meter and phase disagree")
        panels.append(dict(release=release, interval=interval, counts=data.tolist(), failed=failed))
    return dict(work_estimate=estimate, work_radius=error, readings=panels)


def threshold(field, charged, gain, rng):
    """Select zero free quanta at recombination. Both odd modes remain active."""
    z, _ = hands(field, charged, gain, (True, True))
    success = exp(-float(field.occupations.sum()))/8
    # The common decoder uses the positive-angle convention.
    data, failed = counts(rng, z.conjugate(), fork.RETAINED, success)
    interval = fork.decode(data, risk=.004)
    prediction = field.gradient + gain + .5*charged
    if not interval[0] <= prediction <= interval[1]:
        raise ArithmeticError("Zero-quantum phase disagrees with direct energy")
    return dict(charged=charged, gain=gain, success=success, prediction=prediction,
                interval=list(map(float, interval)), failed=failed, counts=data.tolist())


def run(collider):
    s.verify(collider)
    mesh, step = fork.collider_stepper(s.wiring()[0], collider)
    rng = np.random.default_rng(869890)
    for case in s.CASES:
        work, records = s.electric_meter(case, mesh, step)
        field = pair_radiation.response(case)
        if abs(work-field.work) > 1e-10:
            raise ArithmeticError("Local records disagree with full field propagation")
        lo, hi = connector(case)
        if not lo <= field.gradient <= hi:
            raise ArithmeticError("Unresolved static subtraction")
        raw = raw_comparison(field, work, len(records), rng)
        selected = [threshold(pair_radiation.response(case, charged), charged, gain, rng)
                    for charged in (True, False) for gain in (1., .5)]
        yield dict(case=case, gradient=[lo, hi], source_work=work, controls=raw,
                   transfers=records, zero_quanta=selected)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--collider", required=True)
    for panel in run(parser.parse_args().collider):
        print(json.dumps(panel, allow_nan=False))
