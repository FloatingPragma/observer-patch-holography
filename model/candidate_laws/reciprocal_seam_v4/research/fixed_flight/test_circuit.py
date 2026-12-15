"""Check the real-space generator, neutral distance scale and occupied preparation."""

import json
from math import exp, factorial, sqrt

import numpy as np
from scipy.linalg import expm

from ...dynamics import RATE
from ..matched_supply import rail
from ..port_crossings.tree import Tree
from . import circuit, ground, plan, replay


def test_neutral_colour_ruler():
    # Bound all omitted amplitudes, including both representatives of the cut.
    b = 2*2**16*exp(4/17)/factorial(16)/(1-2/17)
    assert 256*(2+b)*b+512*b*b < 1e-5
    u = circuit.tag_step()
    assert np.linalg.norm(u @ u.conj().T-np.eye(32)) < 1e-12
    d = np.minimum(np.arange(32), 32-np.arange(32))
    assert np.max(abs((d**2 @ abs(u @ u[:, 0])**2)-8*RATE**2)) < 1e-10
    # Replacing every sign by a positive exchange keeps the probabilities here.
    t = np.roll(np.eye(32), 1, axis=0)
    same = expm(-1j*RATE*(2*np.eye(32)-t-t.T))
    assert np.max(abs(abs(same)-abs(u))) < 1e-12


def test_electric_ranges_and_route_signs():
    # Each subtree starts with exactly its B seats occupied. Cover the full range.
    total = 48*plan.SIZE
    initial = sum(1 << j for j in range(total) if j % 48 >= 24)
    sizes = set()

    def check(i, j):
        occupied = (initial >> i & ((1 << (j-i))-1)).bit_count()
        sizes.add(max(occupied, j-i-occupied))
        if j-i > 1:
            mid = (i+j)//2
            check(i, mid)
            check(mid, j)

    check(0, total//2)
    check(total//2, total)
    assert max(sizes) == 192
    for length in sizes:
        r = rail.certify(length)
        assert all(a+b == r["total"] for a, b in zip(r["prices"], r["levels"], strict=True))
    for side in range(2):
        tree = Tree(total, 6*side-3)
        h = circuit.route(side)
        for i, j in zip(*h.nonzero(), strict=True):
            i, j = int(i), int(j)
            if j <= i:
                continue
            # Include the closing bridge with all its intervening spectators.
            word = (initial | (1 << i)) & ~(1 << j)
            after, sign = tree.transfer(word, i, j)
            count = ((word >> (i+1)) & ((1 << (j-i-1))-1)).bit_count()
            assert sign == (-1)**count
            assert tree.transfer(after, j, i) == (word, sign)


def test_whole_ring_and_active_ramp():
    report = ground.run()
    json.dumps(report, allow_nan=False)
    for row in report["rows"]:
        h = circuit.route(row["side"]).toarray()
        m = h[:24, :24]
        e = np.linalg.eigvalsh(h)
        n = len(e)//2
        ramp = row["ramp"]
        assert e[n-1] < 0 < e[n]
        assert abs(ramp["floor"]-sum(e[:n])) < 1e-9
        assert abs(row["energy"]-ramp["floor"]) < 1e-8
        assert np.max(abs(e[n:n+2]-ramp["minimum"])) < 1e-11
        assert abs(e[n+2]-ramp["next"]) < 1e-11
        assert ramp["leak"] < 5e-10 and row["quick"]["leak"] > 2
        assert 312 < row["kick"] < 313
        assert -215 < ramp["switch"] < -214
        lo, hi = row["training"]["fit"]["price"]
        assert .115 < lo < ramp["minimum"] < hi < .12
        assert len(row["waves"]) == 21 and replay.deviation(row["waves"], "chord") < 0
        # The equal feed acts as one isolated Rabi pair on every input column.
        j = np.tile(np.eye(48, 24), (plan.SIZE, 1))/sqrt(plan.SIZE)
        assert np.linalg.norm(h @ j-j @ m) < 1e-12
        coupling = np.block([[m, RATE*np.eye(24)], [RATE*np.eye(24), j.T @ h @ j]])
        u = expm(-2j*coupling)
        assert np.linalg.norm(u[:24, :24]) < 1e-12
        assert np.linalg.norm(u[24:, :24]+1j*expm(-2j*m)) < 1e-12
