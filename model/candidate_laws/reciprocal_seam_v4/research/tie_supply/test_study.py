from fractions import Fraction as F

import numpy as np

from . import study
from ..work import code_check


def test_same_movement_and_order_reversal():
    u = study.run()["trials"]
    for h, expected in ((0, (21, 52)), (-2, (61, 32))):
        n, p = u[h]["N"], u[h]["P"]
        assert (
            int(n["initial_with_leg_and_closing"]),
            int(p["initial_with_leg_and_closing"]),
        ) == expected
        assert F(n["work"][1]) - F(p["work"][1]) == F(7, 72)
        assert n["paired_debit_eighteenths"][3] == "3/2"
        assert p["paired_debit_eighteenths"][3] == "-1"
        for key in ("N", "P"):
            assert u[h][key]["work"] == u[0][key]["work"]
    assert u[0]["N"]["work"][15] == "124925/1769472"
    assert u[0]["P"]["work"][15] == "-6343/884736"


def test_visibility_and_phase_cancellation():
    for p, sharp, cut in ((0, F(8, 9), 84), (1, F(2, 9), 127)):
        d = study.shifts(study.patterns(p), 0)
        assert study.score(d, 1) == sharp
        assert study.score(d, cut - 1) <= 7 < study.score(d, cut)
        assert study.score(d, 1024, 1) < 7
    # Explicit time propagation for two initial marks attached to one link.
    b = np.arange(64, 80)
    for increment in (0, np.pi / 2):
        for t in (0, 1, 15):

            def bank(mark):
                v = np.zeros(100, complex)
                v[b + mark] = np.exp(1j * increment * b - 1j * t * (b + mark) / 108) / 4
                return v

            for a, c in ((0, 1), (0, 9), (2, 18)):
                expected = (
                    max(0, 16 - abs(c - a)) / 16 * np.exp(1j * increment * (a - c))
                )
                assert abs(np.vdot(bank(a), bank(c)) - expected) < 1e-12


def test_booked_control():
    # Every reserve component gives the same final sectors on the held code.
    for start in (64, 64 + 1023):
        for i in range(1, 6):
            out = study.exchange(i, 0, 0, start)
            assert out.admitted
            for k in range(1, 6):
                if (i <= 3) != (k <= 3):
                    continue
                back = study.exchange(0, k, out.term.flux, out.reserve)
                assert back.admitted
                f = back.term.flux
                assert back.reserve == start - f * f
                assert code_check.sectors()[(f, 9 - f * f, -f, None)][k - 1, i - 1] == 1
    result = code_check.run()
    assert result["probabilities"] == 904320
    assert result["max_error"] < 5e-12 and result["paid"]["rank"] == [9, 10, 12]
