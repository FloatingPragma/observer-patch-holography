"""Compare with the registered action and prove the readout margins."""

from copy import deepcopy
from hashlib import sha256
from itertools import product
from math import pi

import numpy as np
import pytest
from flint import arb, ctx
from scipy.linalg import expm

from ... import dynamics
from . import pair_sites
from . import pair_window as bank


def test_counts_and_nonselective_selection():
    assert (
        sha256(bank.FILE.read_bytes()).hexdigest()
        == "c736124b4157a7a98bc7cf4aa495646983da15a7f4d09935fc83c6cde7679402"
    )
    sites = pair_sites.cases()
    rows = bank.samples()
    result = bank.check(rows, sites)
    assert result["held"] == 704
    assert result["largest_error"] < 0.00002528
    assert result["largest_allowance"] < 0.00006411
    assert result["minimum_copy_gap"] > 0.00349
    assert result["minimum_wrong_contrast_error_at_two"] > 0.00277
    for column, broken in ((0, 0), (2, -4), (7, rows[0][-1]), (8, rows[0][-2])):
        damaged = deepcopy(rows)
        damaged[0][column] = broken
        with pytest.raises(AssertionError):
            bank.check(damaged, sites)
    with pytest.raises(ValueError):
        bank.check(rows[:-1], sites)


def test_two_visit_lean_premises_and_beyond():
    with ctx.workprec(128):
        for q in (1, 3, 4):
            g, d = arb.pi() / 4, arb(q**2) / 216
            w = 2 * (g**2 + d**2).sqrt()
            a = 4 * g**2 / w**2
            p = a * (1 - w.cos()) / 2
            assert arb("0.99") < a < 1
            assert abs(w.cos()) < arb("0.008")
            assert abs(p - arb("0.5")) < arb("0.001")
            for n in (1, 257, 258, 10**18):
                gaps = []
                for j in (n, n + 1):
                    hit = a * (1 - (w * j).cos()) / 2
                    before = a * (1 - (w * (j - 1)).cos()) / 2
                    interrupted = p + (1 - 2 * p) * before
                    gaps.append(abs(hit - interrupted))
                assert any(delta > arb("0.34") for delta in gaps)


def test_actual_link_dressing_and_terminal_charge():
    # Every compatible colour, both charge orientations, both address orders.
    covered = set()
    for record in pair_sites.cases():
        i, j = record["homes"]
        q, r = record["charges"]
        if (i < j, q, r) in covered:
            continue
        covered.add((i < j, q, r))
        for u, v in product(range(1, 6), repeat=2):
            if (dynamics.Q[u], dynamics.Q[v]) != (q, r):
                continue
            x = dynamics.Sector([(i, j)], {i: u, j: v}, [0])
            assert len(x.words) == 2 and x.fluxes == ((0,), (r - q,))
            assert [dynamics.Q[w[x.owners.index(i)]] for w in x.words] == [q, r]
            np.testing.assert_allclose(
                x.hamiltonian,
                [[pi / 4, -pi / 4], [-pi / 4, pi / 4 + (q - r) ** 2 / 108]],
                rtol=0,
                atol=1e-15,
            )
            step = expm(-1j * x.hamiltonian)
            p = abs(step[1, 0]) ** 2
            for n in (1, 2, 3, 6, 11, 20, 37, 61, 103, 257, 258, 1025):
                free = np.linalg.matrix_power(step, n)
                interrupted = np.linalg.matrix_power(step, n - 1)
                a, w = bank.law(abs(q - r))
                assert abs(abs(free[1, 0]) ** 2 - bank.hit(a, w, n)) < 1e-12
                measured = (abs(interrupted) ** 2 @ abs(step[:, 0]) ** 2)[1]
                assert abs(measured - p - (1 - 2 * p) * bank.hit(a, w, n - 1)) < 1e-12
    assert len(covered) == 12


def test_immobile_and_deterministic_limits():
    # No interference gap remains at either excluded endpoint.
    for p in (0, 1):
        for n in range(1, 12):
            assert (n * p) % 2 == p + (1 - 2 * p) * (((n - 1) * p) % 2)
