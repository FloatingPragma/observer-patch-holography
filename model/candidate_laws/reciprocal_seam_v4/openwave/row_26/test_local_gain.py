from fractions import Fraction as F
import json

import numpy as np

from . import local_gain as m
from .history_check import compare


def test_actual_repeats_and_changed_input():
    data = json.loads(m.OUT.read_bytes())
    compare(m.read(), data)
    rows = data["readings"]
    assert abs(rows["A"]["example_gain"] - rows["B"]["example_gain"]) < 1e-8
    assert rows["second_harmonic"]["example_gain"] < 0.91
    assert rows["second_harmonic"]["repeats"][2] < 0.691
    assert rows["second_harmonic"]["repeats"][0] > 0.705


def test_repeats_with_phase_error():
    # Independently evolve both parity sectors, recording just equality of the
    # first colour before and after. Any common basis works on these marginals.
    odd = m.clock.src.o.patch.a.ODD
    even = np.eye(9) - odd
    for angle in (1.1, np.pi / 2, 1.9):
        gate = even + np.exp(-1j * angle) * odd
        for p in (0, 0.2238760453, 1):
            prob = 0
            for j in range(3):
                sel = np.kron(np.diag(np.arange(3) == j), np.eye(3))
                yes = sel @ gate @ sel
                rho = p * odd / 3 + (1 - p) * even / 6
                prob += np.trace(yes @ rho @ yes.conj().T).real
            assert abs(4 * (1 - prob) - (1 + p) * (1 - np.cos(angle))) < 1e-13


def test_gain_limits():
    assert m.DELTA - m.DELTA**3 / 6 > 2 * m.EPS
    for rep, cap in enumerate((F("1.000048"), F("1.000276"))):
        p, s, (lo, hi) = m.limits(F(".2238760453"), F(".6940309887"), rep)
        assert F(".223869") < p[0] < p[1] < F(".223883")
        assert F(".55003") < s[0] < s[1] < F(".55012")
        assert F("2.8554") < lo < hi < F("2.85582")
        assert (hi / lo) ** 2 < cap
        assert cap * F("1.00224") < F("1.00252") < F("1.0119")
    # If the *wait* itself can change across the stationary runs, the
    # inferred gain can cross the required value at identical active steps.
    assert (1 + F("1.02")) / 2 > F("1.0096")
