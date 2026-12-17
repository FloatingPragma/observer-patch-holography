"""A matched loading and transfer with every mean inclusive link price fixed."""

import numpy as np
import pytest

from . import route_price as price
from .test_route_coherence import P, pad, prices

# Number of ORIGINAL visits completed, per four-turn insertion. Use edge order
# DB, BA, AC, CX, XZ, CU, UT even for coincident insertion points.
PROGRAMS = {
    "centre": (
        ((35, 35), (48, 48), (46,), (45, 45), (49, 47), (47,), (21, 0)),
        ((8, 26), (18, 25), (32,), (29, 29), (49, 46), (47,), (39, 0)),
    ),
    "plus": (
        ((47, 47), (33, 33), (46,), (48, 6), (34, 32), (32,), (0, 0)),
        ((30, 12), (21, 33), (12,), (6, 6), (34, 0), (32,), (6, 16)),
    ),
}
LOW = {"centre": (21, 22, 10, -12, 3, 0, 5), "plus": (9, 16, 11, -8, 4, 0, 7)}
COUNTS = np.array([13, 21, 14, 17, 14, 9, 14])
EXPOSED = np.array([1, 0, 1, 0, 1, 0, 1])
echo = price.echo


def ledger(name, slots):
    word = price.src.radii.BALANCED[name]
    seq = pad(word, [(n, k) for k, times in enumerate(slots) for n in times])
    np.testing.assert_array_equal(np.bincount(seq), COUNTS)
    # Independent Gaussian-integer evolution. A single visit costs a quarter
    # of that prefix's loop. Disjoint contacts share the incoming frame.
    u, travel, menu = prices(seq)
    np.testing.assert_array_equal(u, prices(word)[0])
    cost = np.zeros((7, 3, 3), complex)
    interval = np.zeros_like(cost)
    code = echo.basis(echo.COMPLEMENT)
    v = code
    schedule = echo.packed(seq) + [echo.LEFT, echo.RIGHT]
    assert len(seq) == 102 and len(schedule) == 104
    for n, contacts in enumerate(schedule):
        if n == 102:
            np.testing.assert_array_equal(cost.sum(axis=0), travel)
            price.src.d.close(v, u @ code)
        for k in contacts:
            exact = menu[min(n, 102), k] / 4
            # The final two layers have mutually disjoint support. The second
            # layer's odd effects are unchanged by the first one.
            odd = price.meter(k)[2]
            price.src.d.close(2 * v.conj().T @ odd @ v, exact)
            cost[k] += exact
            if n >= 102:
                interval[k] += exact
        v = echo.pulse(contacts) @ v
    np.testing.assert_array_equal(interval.sum(axis=0), 2 * P)
    price.src.d.close(v, u @ code @ np.diag([-1j, -1j, 1]))
    # The uniform terminal reader uses a fresh copy and counts every miss.
    odd_mean = sum(price.src.d.branches(j)[2] for j in range(4)) / 4
    price.src.d.close(v.conj().T @ odd_mean @ v, P / 4)
    return np.stack([cost, interval]).diagonal(axis1=-2, axis2=-1).real


def law(p):
    return np.array([p / 2, p / 2, 1 - p])


@pytest.mark.parametrize("name", PROGRAMS)
def test_every_contact_and_combined_response(name):
    reg = price.src.d.check()
    assert (
        reg["manifest"]
        == "e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a"
    )
    low, high = (ledger(name, slots) for slots in PROGRAMS[name])
    unit = np.array(LOW[name]) / 4
    slope = law(1) - law(0)
    for table, factor in ((low, 1), (high, 2)):
        np.testing.assert_array_equal(table[0] @ slope, factor * unit)
        np.testing.assert_array_equal(table[1] @ slope, EXPOSED / 2)
    base = (low + high) @ law(0.5) / 2
    terminal = []
    for t in (-1 / 16, 1 / 16):
        a, b = law(0.5 + 4 * t), law(0.5 - 2 * t)
        marginal = (a + b) / 2
        np.testing.assert_array_equal(marginal, law(0.5 + t))
        combined, exposure = (low @ a + high @ b) / 2
        np.testing.assert_array_equal(combined, base[0])
        np.testing.assert_array_equal(exposure, base[1] + t * EXPOSED / 2)
        # Average over the four exposure links, which preserve their own odd rates.
        terminal.append(exposure.sum() / 8)
        np.testing.assert_array_equal(
            combined - exposure, base[0] - base[1] - t * EXPOSED / 2
        )
        # Erase the program-label correlation without changing either marginal.
        independent = (low + high) @ marginal / 2
        np.testing.assert_array_equal(independent[1], exposure)
        np.testing.assert_array_equal(independent[0] - combined, 1.5 * t * unit)
        assert (independent[0] - combined).sum() != 0
    assert terminal == [7 / 64, 9 / 64]
