"""Independent field, sign, compression and support controls."""

from fractions import Fraction as F
import json
from math import atan2, isclose, sqrt

import sympy as sp

from model.candidate_laws.reciprocal_seam.electric import CHARGE_THIRDS, repair_terms
from model.candidate_laws.reciprocal_seam.openwave.row_02.enclosure.transport.transfer.birth import (
    measure as m,
)


def test_replay_and_balanced_opening():
    data = json.loads(m.OUT.read_bytes())
    assert m.run() == data
    face = data["ring"]
    original = json.loads(m.trace.copies.OUT.read_bytes())["separated"]["initial"]
    stocks = [original[str(i)] for i in face]
    assert stocks == [6, 0, 1, 2, 3, 4]
    before = list(map(F, data["before"]))
    assert sum(before) == 0
    assert [e-before[i-1] for i, e in enumerate(before)] == [
        CHARGE_THIRDS[s] for s in stocks
    ]
    for t in repair_terms(*stocks[:2], before[0]):
        after = [F(t.flux), *before[1:]]
        branch = data["branches_by_receiver"][str(t.right)]
        assert t.left == branch["donor"] and t.flux - before[0] == branch["flux"]
        assert sum((u*u-v*v)*i for i, (u,v) in enumerate(zip(after, before), 1)) == 0
        # Solve for the new gradient, price the oscillator by its mode action.
        static = [x-sum(after)/6 for x in after]
        release = (sum(x*x for x in before) - sum(x*x for x in static))/36
        assert release == F(branch["radiation"])
        gap = 3*atan2(sqrt(5), 2)
        delta = float(release) * (gap/sqrt(5)-1)
        assert isclose(delta, branch["principal_correction"], abs_tol=1e-12)
        assert isclose(delta/2, branch["midpoint_moment"], abs_tol=1e-12)


def test_incoming_sector_and_conditional_price():
    # Inject three distinct electric inputs. The moved outputs are shifted
    # by three thirds. Neither the coin nor the field selects the branch.
    keys = {}
    u = sp.zeros(12, 3)
    for col in range(3):
        for t in repair_terms(6, 0, col-1):
            row = keys.setdefault((t.right, t.collar, t.flux), len(keys))
            u[row, col] = t.amplitude
    keep = sp.diag(*(int(key[0] == 5) for key in keys))
    assert u.T*u == sp.eye(3) and u.T*keep*u == sp.eye(3)/2
    lower, upper, support = sp.symbols("lower upper support", real=True)
    impulse = (lower+support)*keep + upper*(sp.eye(12)-keep)
    assert 2*u.T*keep*impulse*u == (lower+support)*sp.eye(3)
    assert m.payment(0, 0, -F(1, 12)) == F(1, 12)
    # Mixing in an outside incoming index can saturate the leakage term.
    seed = sp.Matrix([1, 0])
    selection = sp.ones(2)/2
    off_sector = sp.Matrix([[0, 1], [1, 0]])
    assert seed.dot(off_sector*seed) == 0
    assert 2*seed.dot(selection*off_sector*seed) == (off_sector*seed).norm() == 1


def test_bank_interference_and_sharp_bound():
    # Before the last echo the two normalized components have equal phase.
    # Projecting on stay and move gives the sum and difference of bank kets.
    result = json.loads(m.OUT.read_bytes())["echo"]
    for mode, overlap in [("no_bank", 1), ("same_bank", 1), ("fresh_bank", 0),
                          ("fresh_after_old", 0)]:
        assert list(map(F, result[mode])) == [F(1+overlap, 2), F(1-overlap, 2), 0]
    width = F(1, 6)
    p = F(99, 100)
    # Interchange the coordinates of two unit bank states. The moment
    # spectrum {0,width} attains the bound at fixed overlap.
    x = (sp.sqrt(p) + sp.sqrt(1-p))/sp.sqrt(2)
    y = (sp.sqrt(p) - sp.sqrt(1-p))/sp.sqrt(2)
    assert sp.simplify(x*x + y*y) == 1
    assert sp.simplify(2*x*y) == 2*p-1
    assert sp.simplify((width*(x*x-y*y))**2) == m.support_bound_squared(p, width)
