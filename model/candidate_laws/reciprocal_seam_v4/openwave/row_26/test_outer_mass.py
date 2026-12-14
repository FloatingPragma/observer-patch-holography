"""Independent checks of the outer mass comparison and its conditional error bounds."""

from fractions import Fraction as F
from itertools import product
import json
from math import log, pi, sqrt

import numpy as np

from . import outer_mass as m
from .history_check import compare
from .test_contact_clock import native
from .test_stress_balance import chain

DATA = json.loads(m.OUT.read_bytes())
CASES = DATA["trials"]
OPT = DATA["propagation"]


def test_replay_and_positive_tags():
    compare(m.read(), DATA, tuple(CASES["ref"]) + ("normalized",))
    # Independent pooled reconstruction, using rounded frequencies.
    for row in CASES.values():
        blank, tag = np.moveaxis(np.array(row["blank_tag"]) / m.UNIT, 2, 0)
        weights = np.array([[8, 0, 0], [6, 6, 6], [0, 4, 9]])
        assert abs(blank - 1 / 3).max() < 1e-10
        q = (weights * (4 * (tag - blank) - 1 / 3)).sum() / 3
        assert abs(12 * q - row["outer_mean"] / m.UNIT) < 7e-8


def test_operator_identity_and_independent_preparations():
    # Dyadic equality on all 243 columns. The outer difference measures
    # the conserved total even when the distribution moves during A.
    (a, (q, *_)), (_, (next_q, *_)) = chain(5, 3)
    moved = a.conj().T @ next_q @ a
    assert np.array_equal(moved.sum(axis=0), q.sum(axis=0))
    radii = np.arange(1, 4)
    w = 6 * np.maximum(radii[:, None] ** 2 - np.arange(-2, 3) ** 2, 0)
    assert np.array_equal(w, radii[:, None] * m.t.sb.r.TICKETS)
    profiles = np.einsum("ij,jkl->ikl", w, (q + moved) / 2)
    assert np.array_equal(profiles[2] - profiles[1], 30 * q.sum(axis=0))
    # Reconstruct the first turnover using the registered native chart.
    g, h = native()
    rho = m.t.j.prepare()[0]
    psi, erased = m.s.st.launch()
    trial = dict(
        uniform=m.s.mono("00000"),
        ref=rho,
        psi=psi,
        blind=(rho + psi) / 2,
        erased=erased,
        shifted=m.s.mono("01111"),
    )
    for key, r in trial.items():
        out = g @ r @ g.conj().T
        still = np.linalg.norm(h @ out @ h.conj().T - r)
        pre = np.einsum("kij,ji->k", q, r).real
        post = np.einsum("kij,ji->k", next_q, out).real
        if key == "shifted":
            assert still > 0.1 and abs(pre - post).max() > 0.1
        else:
            assert still < 1e-12 and abs(pre - post).max() < 1e-12
        assert abs(pre.sum() - post.sum()) < 1e-12
        scores = w @ ((pre + post) / 2)
        assert abs(scores - np.array(CASES[key]["moments"]) / m.UNIT).max() < 1e-11


def test_exact_witness_and_exposure_control():
    # Stationary shell weights and arithmetic before rounding or division.
    for label, o, i, expected in (
        ("ref", F(1, 3), F(1, 3), 52),
        ("psi", F(1, 3), F(2, 3), 68),
        ("blind", F(1, 3), F(1, 2), 60),
        ("erased", F(1, 2), F(1, 2), 78),
    ):
        d = [a * o + b * i for a, b in ((6, 12), (96, 84), (366, 204))]
        assert [v * m.UNIT for v in d] == CASES[label]["moments"]
        assert 2 * (d[2] - d[1]) == 5 * expected
        assert 12 * (9 * o + 4 * i) == expected
    # No common multiplier of bare active action (pi/2)(o+i) gives both masses.
    assert F(68, 52) < F(3, 2)
    # Matched fractional lapse calibration, in energy times L units.
    assert (
        abs(DATA["calibration_z_times_action"] / m.UNIT - log(2) / (400 * pi)) < 1e-10
    )


def test_positive_measure_slack():
    a = F(9, 4)
    eps = delta = F(1, 1000)
    assert OPT["stations"] == [float(a), 3] and OPT["errors"] == [
        float(eps),
        float(delta),
    ]
    k = (9 - a * a) / (a * a - 4)
    # Point mass at squared radius s. Both the error and cost are affine
    # between the knots 0,4,a²,x²,9 and constant outside. At the station
    # test both one-sided values. Moving x right only decreases the maximum
    # omitted fraction, so the worst omitted endpoint is a².
    for s, included in (
        (0, 1),
        (4, 1),
        (a * a, 1),
        (a * a, 0),
        (9, 1),
        (9, 0),
        (16, 0),
    ):
        w = F(max(9 - s, 0) - max(4 - s, 0)) / 2
        cost = F(5, 2) - w
        assert cost >= 0 and (cost == 0) == (s <= 4)
        assert abs(F(5, 2) * included - w) <= k * cost
    # Errors on D3-D2 for the two arms. The joint positive budget is
    # maximized at a corner, all slack can be spent on either arm.
    bound = F(0)
    for e0, e1 in product((-2 * eps, 2 * eps), repeat=2):
        spent = 5 * delta - e0 - e1
        bound = max(bound, F(2, 5) * (abs(e1 - e0) + k * spent))
    slack = 2 * eps + F(5, 2) * delta
    assert bound == 4 * k * slack / 5
    # Pressure per unit slack costs at most 2/[x(x²−4)] for x≥a through 3.
    pressure = 4 * slack / (a * (a * a - 4))
    assert (
        m.s.pack(np.asarray([float(slack), float(bound), float(pressure)]))
        == OPT["normalized"][:3]
    )
    # Without the mass cap the same three psi moments admit matter outside 2.
    # Discrete positive witnesses, no smooth source inferred.
    for y in (F(4), F(5)):
        atoms = [(0, 20), (1, 32), (y, 80 / (9 - y))]
        assert [
            sum(max(r * r - x, 0) * v for x, v in atoms) / 2 for r in (1, 2, 3)
        ] == [10, 88, 258]
        assert sum(v for x, v in atoms) == (68 if y == 4 else 72)


def test_independent_ray_quadrature():
    # Differentiate the sweep integral at fixed launch sine and separately
    # add the change in the arrival angle. The clock has no angular term.
    a, c = OPT["stations"]
    b = a * OPT["launch_sine"]
    nodes, weights = np.polynomial.legendre.leggauss(32)
    x = (a + c) / 2 + (c - a) * nodes / 2
    weights *= (c - a) / 2
    cos = np.sqrt(1 - (b / x) ** 2)
    clock = weights @ (1 / x**2)
    n = 1 / a - 1 / x
    sweep = weights @ (b / x**2 * (1 / (x * cos) + n / cos**3))
    bend = sweep + clock * b / sqrt(c * c - b * b)
    em, ep = np.asarray(OPT["normalized"][1:3]) / m.UNIT
    independently = np.asarray(
        [
            16 * clock,
            16 * bend,
            em * clock + ep,
            em * bend + ep * b / sqrt(a * a - b * b),
        ]
    )
    assert (
        abs(independently - np.asarray(OPT["normalized"][3:]) / m.UNIT).max() < 1.5e-10
    )
    assert independently[0] - independently[2] > 1.76
    assert independently[1] - independently[3] > 1.72
