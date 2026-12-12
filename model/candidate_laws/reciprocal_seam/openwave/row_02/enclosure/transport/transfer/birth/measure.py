"""Measure the moment change across a balanced strict opening and audit its support."""

import argparse
from fractions import Fraction as F
from hashlib import sha256
import json
from math import acos, sin
from pathlib import Path

import numpy as np
import sympy as sp

from .....coherent_reference.split import measure as pair
from .....ring_reference.copies.centroid import measure as trace

OUT = Path(__file__).with_name("readings.json")


def payment(change, field, other):
    """Price above vacancy from a calibrated energy moment in baseline units."""
    return change - field - other


def support_bound_squared(stay_min, width):
    """Common fresh input, two pure conditional outputs, given moment range."""
    assert F(1, 2) <= stay_min <= 1 and width >= 0
    return width**2 * (1 - (2*stay_min - 1)**2)


def bank_test(echo, receiver, pulses):
    """Use the actual dressed five-dimensional echo. The bank is a control."""
    b = sp.eye(5)[:, 0]
    j = sp.Matrix((echo * 4).astype(int)) / 4
    np.testing.assert_array_equal(np.array(j, float), echo)
    p = j * b
    assert j == sp.eye(5) - (b-p)*(b-p).T
    moved = sp.diag(*map(int, receiver == pair.native.L))
    stay = sp.eye(5) - moved - b*b.T
    assert (p.T * moved * p)[0] == (p.T * stay * p)[0] == sp.Rational(1, 2)
    mask = sp.eye(5) - (1+sp.I)*moved
    phase = b*b.T - sp.I*(stay+moved)
    np.testing.assert_allclose(pulses[0]**3, np.array(phase.diagonal(), complex)[0],
                               atol=1e-12, rtol=0)

    # Swap |b,0> and |p,1>. The bank carries the price from receiver to donor.
    kron = sp.kronecker_product
    zero, one = sp.eye(2)[:, 0], sp.eye(2)[:, 1]
    step = kron(b, zero) - kron(p, one)
    bank = sp.eye(10) - step*step.T
    units = kron(stay+moved, sp.eye(2)) + kron(sp.eye(5), zero*zero.T)
    assert bank.T * units * bank == units and bank**2 == sp.eye(10)
    before = phase*j*mask*p
    after = kron(phase, sp.eye(2))*bank*kron(mask*p, one)
    assert sp.simplify(after - kron(b*b.T*before, zero)
                       - kron((stay+moved)*before, one)) == sp.zeros(10, 1)
    # Keep the first bank. Insert the fresh one between the pair and that bank.
    both = kron(b*b.T*before, zero, zero) + kron((stay+moved)*before, zero, one)

    def rates(state, dim):
        return [str(sp.simplify((state.H*kron(proj, sp.eye(dim))*state)[0]))
                for proj in (stay, moved, b*b.T)]

    bound = support_bound_squared(F(99, 100), F(1, 6))
    assert bound < F(1, 12)**2
    return dict(
        order=["stay", "move", "blank"],
        no_bank=rates(j*before, 1),
        same_bank=rates(bank*after, 2),
        fresh_bank=rates(bank*kron(before, zero), 2),
        fresh_after_old=rates(kron(bank, sp.eye(2))*both, 4),
        sensitivity=dict(stay_min="99/100", width="1/6", bound_squared=str(bound)),
    )


def run(collider=None):
    raw = trace.OUT.read_bytes()
    data = json.loads(raw)
    assert data["copies_sha256"] == sha256(trace.copies.OUT.read_bytes()).hexdigest()
    if collider:
        assert json.loads(json.dumps(trace.run(collider))) == data
    lead, terms, echo, receiver, pulses = pair.apparatus(collider)
    assert lead["manifest_sha256"] == data["manifest_sha256"] == pair.native.l.MANIFEST
    a, h = data["faces"][0][:2]
    assert (a, h) == (pair.A, pair.H)
    records = data["oriented_electric_means"]
    start = list(map(F, records["0"][0]))
    assert sum(start) == 0
    readings = {}
    for x, y, flux, coin, collar, signed in terms:
        move = int(y == pair.native.L)
        assert flux == move*3 and signed == 2*move-1 and collar == 2
        field = list(map(F, records[str(move)][0]))
        assert field == [start[0]+flux, *start[1:]]
        assert [v*v for v in field] == [v*v for v in start]
        rad = sum(field)**2 / (6*36)
        t = acos(2/3)
        extra = (t/sin(t) - 1) * float(rad)
        # Projection of the additive correction at the baseline midpoint.
        readings[str(y)] = dict(
            donor=x, receiver=y, flux=flux, quadratic_change="0",
            radiation=str(rad), principal_correction=round(extra, 12),
            midpoint_moment=round(extra/2, 12),
        )
    assert len(readings) == 2
    return dict(
        **{k: data[k] for k in ("release", "run", "lead", "manifest_sha256")},
        source_sha256=sha256(raw).hexdigest(), ring=data["faces"][0],
        before=list(map(str, start)), probability_each="1/2",
        branches_by_receiver=readings, echo=bank_test(echo, receiver, pulses),
        scope="Calculated balanced opening. No measured boost or support calibration.",
        lower_price=None,
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--collider", type=Path)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        raise SystemExit("Use assertions")
    body = json.dumps(run(args.collider), indent=2) + "\n"
    if args.verify:
        assert OUT.read_text() == body
    else:
        OUT.write_text(body)
