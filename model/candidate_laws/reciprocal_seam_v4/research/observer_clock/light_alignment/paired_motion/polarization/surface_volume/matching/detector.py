"""Operate both surface shifts in the residue basis. Include all return bands."""

import json

import numpy as np

from .... import survey
from ....bulk import repeat
from ... import supply, transport
from ...fixed_fork import fork
from .. import continuum
from ..frames import meter
from . import bands, forecast

RULES = ("matching", "flat", "mean", "fixed")


def terminals(count, rule):
    first = fork.partition()
    charged = np.array(supply.price(first))
    balanced = np.array([sum(supply.price(supply.line(f, f)[:2])) for f in first])
    if not np.all(balanced == 0) or charged.sum() != 0:
        raise ValueError("Check the two terminal configurations")
    if rule == "fixed":
        return np.tile(charged, (count, 1))
    if rule == "mean":
        return np.tile(charged/count, (count, 1))
    if rule not in RULES:
        raise ValueError("Unknown placement")
    values = np.tile(balanced, (count, 1))
    values[0] = charged
    return values


def operator(pattern, L, pitch, rule):
    count = L**3
    onsite = terminals(count, rule)
    q = np.zeros((2*count, 2*count), complex)
    phase = continuum.surfaces(pattern, repeat.BASIS @ pitch/count)
    # Rows are the charge reports. A single move changes the difference
    # between the right mark and the partner calculated on the left.
    for j, (h, left, right) in enumerate(pattern.directions):
        target = left if rule == "flat" else left+L*(h+L*left)
        shifted = (np.arange(count)+right-target) % count
        move = np.eye(count)[shifted]
        p = (np.eye(2)+np.tensordot(pattern.steps[j], transport.AXES, 1))/2
        q += pattern.rate[j]*np.kron(np.eye(count)-phase[j]*move, p)
    a, b = [np.diag(np.repeat(column, 2)) for column in onsite.T]
    return np.block([[a, q.conj().T], [q, b]])


def response(pattern, L, pitch, rule):
    h = operator(pattern, L, pitch, rule)
    n = L**3
    e, modes = np.linalg.eigh(h)
    if min(abs(e)) < 1e-10 or sum(e < 0) != 2*n:
        raise ValueError("Reference occupation unresolved")
    probes = np.zeros((4*n, 2))
    probes[2*n::2, 0] = 1/np.sqrt(n)
    probes[::2, 1] = 1/np.sqrt(2*n)
    w = abs(modes.conj().T @ probes)**2
    # With all negative seats occupied an addition can enter only the
    # empty subspace. A rejected transfer contributes zero amplitude.
    returned = np.exp(-1j*continuum.STOP*n*e[e > 0]) @ w[e > 0]
    return dict(energy=n*e[2*n], low=w[2*n:2*n+2].sum(axis=0),
                pass_rate=w[e > 0].sum(axis=0),
                amplitude=np.column_stack((returned.real, returned.imag)))


def tail_bound(pattern, L, pitch, limit=.035, cutoff=.065):
    """Uniform over a coarse price range. Requires only the neutral transfer."""
    free = bands.folded(pattern, L, pitch)
    n = len(free)
    distances = n*np.linalg.norm(free[1:], axis=1)-cutoff
    if min(distances, default=np.inf) <= 0 or continuum.STOP*cutoff >= np.pi:
        raise ValueError("Unresolved neutral fold or long phase")
    slope = np.sum(1/distances**2)
    inverse = 1/limit-cutoff*slope
    if inverse <= 0 or n*np.linalg.norm(free[0])+1/inverse >= cutoff:
        raise ValueError("Unresolved low line")
    return slope/inverse**2


def decode(hits, tail):
    """Bound the positive phase from the two B counts and the satellite cap."""
    real, imag = 2*np.asarray(hits)/meter.TRIALS-1
    uncertainty = tail+2*np.sqrt(2)*meter.PAD+forecast.ROUND
    if tail < 0 or np.hypot(real, imag) <= uncertainty:
        raise ValueError("No resolved addition")
    width = np.arcsin(uncertainty/np.hypot(real, imag))
    phase = np.arctan2(-imag, real)
    if not width < phase < np.pi-width:
        raise ValueError("Unresolved phase branch")
    return (phase+np.array([-width, width]))/continuum.STOP


def run():
    data = survey.recover()
    prior = forecast.run()
    homes = {}
    for i, home in enumerate(data.homes):
        pattern, _ = repeat.recover(data, i == 0)
        rng = np.random.default_rng([2026120202, home, 30])
        readings = {}
        for name, pitch in forecast.PITCHES.items():
            expectation = prior["homes"][home]["prediction"][name]
            tests = {}
            for rule in RULES:
                raw = response(pattern, forecast.SIZE, pitch, rule)
                hits = rng.binomial(meter.TRIALS, (1+raw["amplitude"])/2)
                measured = 2*hits/meter.TRIALS-1
                error = np.max(abs(measured-expectation["centre"]), axis=1)
                tests[rule] = dict(**raw, hits=hits, measured=measured, error=error,
                                   margin=expectation["radius"]-error)
                if rule == "matching":
                    cap = tail_bound(pattern, forecast.SIZE, pitch)
                    tests[rule].update(cap=cap, inferred=decode(hits[0], cap))
            readings[name] = tests
        homes[home] = readings
    return dict(manifest=prior["manifest"], extract=prior["extract"],
                contacts=prior["contacts"], shots=meter.TRIALS, homes=homes)


if __name__ == "__main__":
    print(json.dumps(run(), allow_nan=False, default=lambda x: np.asarray(x).tolist()))
