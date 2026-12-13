"""Verify the signed rotation with native repairs, empty circulations and circular modes."""

from fractions import Fraction as F
from hashlib import sha256
import json
from math import isclose

import sympy as sp

from model.candidate_laws.reciprocal_seam.electric import ElectricField, repair_terms
from model.candidate_laws.reciprocal_seam.openwave.row_02.directed_pair import (
    measure as m,
)

DATA = json.loads(m.OUT.read_bytes())
SOURCE = json.loads(m.support.OUT.read_bytes())


def test_collider_against_native_columns():
    assert DATA["source_sha256"] == sha256(m.support.OUT.read_bytes()).hexdigest()
    for name, settings in m.DESIGNS.items():
        plan = m.prepare(SOURCE, *settings)
        trial = DATA["trials"][name]
        initial = {(x, y): F(v) for x, y, v in plan["links"]}
        areas = sp.zeros(4, 1)
        for bits in ("00", "01", "10", "11"):
            field = ElectricField(initial, initial, faces=plan["faces"])
            trace = []
            for n in range(6):
                for bit, (x, y), age in zip(
                    bits, m.CONTACTS, plan["ages"], strict=True
                ):
                    if n == age:
                        labels = plan["labels"]
                        terms = repair_terms(labels[x], labels[y], field.read(x, y))
                        eligible = [
                            t
                            for t in terms
                            if abs(t.flux - t.prior_flux) == 3 * int(bit)
                        ]
                        assert (
                            sum(abs(complex(t.amplitude)) ** 2 for t in eligible) == 0.5
                        )
                        field.apply_term(x, y, eligible[0])
                trace.append([field.read(*tap) for tap in m.TAPS])
                field.step()
            assert list(map(str, trace[0])) == trial["opening"]
            b = m.series(trace)
            s = sp.Matrix(
                [
                    sp.Matrix([[1, 1, 1], list(b[n, :]), list(b[n + 1, :])]).det()
                    for n in range(4)
                ]
            )
            areas += s
            if bits == "11":
                assert list(map(str, s)) == trial["both_turns"]
                assert [
                    [str(x - y) for x, y in zip(row, trace[0], strict=True)]
                    for row in trace[1:]
                ] == trial["both_changes"]
                if name == "forward":
                    assert m.lines(b) == DATA["forward_both"]
            elif bits != "00":
                assert list(map(str, s)) == trial["single_turns"][bits]
        assert list(map(str, areas / 4)) == trial["mean_turns"]
    assert DATA["trials"]["four_faces"]["both_turns"][:2] == ["-2", "-1438/729"]


def test_empty_circulations():
    # On fresh vacant copies, launch only the transverse part of each impulse.
    faces = SOURCE["source"]["faces"]
    loops = [set(m.support.walk(f)) for f in faces]
    edges = sorted({tuple(sorted(e)) for loop in loops for e in loop})
    c = sp.Matrix(
        [[int(e in loop) - int(e[::-1] in loop) for loop in loops] for e in edges]
    )
    gram = c.T * c
    assert gram == 7 * sp.eye(3) - sp.ones(3, 3)
    project = c * gram.inv() * c.T
    field = ElectricField(edges, faces=faces)
    samples = []
    for n in range(6):
        if n < 2:
            delta = 3 * project[:, edges.index(m.CONTACTS[n])]
            for edge, d in zip(edges, delta, strict=True):
                field._put(*edge, field.read(*edge) + F(d))
        assert not any(field.divergence().values())
        samples.append([field.read(*tap) for tap in m.TAPS])
        field.step()
    # Wait for both launches to end. No subtraction of either write is
    # needed to compare every electric change relative to release at n=1.
    b = m.series(samples[1:])
    charged = m.series(DATA["trials"]["forward"]["both_changes"])
    assert b == charged and m.turn(b[0, :], b[1, :]) == -2
    recovered = (2 * sp.eye(3) - gram / 9) * b[0, :].T - b[1, :].T
    assert recovered == sp.Matrix([1, 0, -1])


def test_circular_numbers_and_energy():
    # Represent a real signal as Re(z exp(-in theta)), then Fourier transform z.
    b = m.series([[0] * 3] + DATA["trials"]["forward"]["both_changes"])
    omega = (-1 + sp.I * sp.sqrt(3)) / 2
    numbers = []
    for k in (0, 1, -1):
        v = sp.Matrix([1, omega**k, omega ** (-k)]) / sp.sqrt(3)
        lam = 4 if k == 0 else 7
        c = 1 - sp.Rational(lam, 18)
        s = sp.sqrt(1 - c**2)
        z = b[0, :].T + sp.I * (b[1, :].T - c * b[0, :].T) / s
        a = sp.simplify((v.conjugate().T * z)[0])
        numbers.append(sp.simplify(s * a * sp.conjugate(a) / (12 * lam)))
    uniform, right, left = numbers
    assert sp.simplify((right - left) * 42 * sp.sqrt(3)) == -2
    assert sp.simplify(uniform * sp.sqrt(32) / 3) == sp.Rational(1, 48)
    assert sp.simplify((right + left) * sp.sqrt(203) / 6) == sp.Rational(2, 21)
    for n, q in zip(
        (right, left), DATA["forward_both"]["plane"]["mean_plus_minus"], strict=True
    ):
        assert isclose(float(n), q, abs_tol=1e-13)


def test_turn_invariant_and_control():
    x, y = sp.Matrix(sp.symbols("x:3")), sp.Matrix(sp.symbols("y:3"))
    gram = 7 * sp.eye(3) - sp.ones(3, 3)
    step = 2 * sp.eye(3) - gram / 9
    assert sp.expand(m.turn(y, step * y - x) - m.turn(x, y)) == 0
    trips = DATA["trials"]
    assert [trips[k]["both_turns"] for k in m.DESIGNS if k != "four_faces"] == [
        [str(v)] * 4 for v in (-2, 2, 0, 2)
    ]
    assert (
        trips["forward"]["lower_after_both"]
        == trips["backward"]["lower_after_both"]
        == trips["together"]["lower_after_both"]
    )
