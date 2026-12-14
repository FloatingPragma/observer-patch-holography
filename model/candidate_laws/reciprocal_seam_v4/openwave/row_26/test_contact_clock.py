"""Check full-rank preparations, two simultaneous word readings and a native loop."""

from functools import lru_cache
from itertools import pairwise, product
import json
from math import log, pi

import numpy as np

from ...dynamics import Sector
from . import contact_clock as c
from .history_check import compare

DATA = json.loads(c.OUT.read_bytes())
DIGITS = np.array(list(product(range(3), repeat=5))).T


@lru_cache
def native():
    """Build both matchings from the archived chart, including the electric phase."""
    chart = DATA["chart"]
    path = chart["holders"]
    edges = list(pairwise(path))
    order = np.argsort(chart["priorities"])
    a, ba = np.zeros((2, 243, 243), complex)
    for col, word in enumerate(DIGITS.T + 1):
        s = Sector(
            [edges[j] for j in order],
            dict(zip(path, map(int, word), strict=True)),
            tuple(chart["field"][j] for j in order),
        )
        assert [set(order[list(layer)]) for layer in s.layers] == [{0, 2}, {1, 3}]
        offsets = [s.owners.index(owner) for owner in path]
        labels = np.array(s.words)[:, offsets] - 1
        rows = np.ravel_multi_index(labels.T, (3,) * 5)
        a[rows, col] = s.evolve(1)
        ba[rows, col] = s.evolve(2)
    assert abs(ba.conj().T @ ba - np.eye(243)).max() < 1e-13
    return a, ba @ a.conj().T


def observed(rho, gate, leaders=(1, 3)):
    """Retain coherences through the two first-colour projections and matching."""
    i, j = leaders
    out = np.zeros((3, 3, 3, 3, 3))
    for x, y in product(range(3), repeat=2):
        initial = np.flatnonzero((DIGITS[i] == x) & (DIGITS[j] == y))
        v = gate[:, initial]
        # Diagonal after the actual two pulses, before terminal classification.
        diag = np.einsum("ij,jk,ik->i", v, rho[np.ix_(initial, initial)], v.conj()).real
        left = 2 * (DIGITS[i ^ 1] != x) + (DIGITS[i] != x)
        right = 2 * (DIGITS[j ^ 1] != y) + (DIGITS[j] != y)
        good = (left < 3) & (right < 3)
        assert np.abs(diag[~good]).sum() < 1e-14
        np.add.at(out[x, :, y], (left[good], right[good], DIGITS[4, good]), diag[good])
    assert abs(out.sum() - 1) < 1e-13
    return out


def test_kernel_and_replay():
    compare(
        c.read(),
        DATA,
        (
            "repeats",
            "F",
            "H",
            "baseline",
            "control",
            "largest_word_error",
            "bulk",
            "conditional",
            "completion",
            "full",
            "reversed_order",
            "entropy_slope",
        ),
    )
    # Exact Gaussian integer multiplication with a per-step overflow check.
    op = c.kernel()
    x, y = op.real.astype(np.int64), op.imag.astype(np.int64)
    assert np.array_equal(op, x + 1j * y)
    bound = int((abs(x) + abs(y)).sum(axis=1).max())
    u, v = x, y
    for _ in range(4):
        assert bound * int((abs(u) + abs(v)).max()) < 2**53
        u, v = x @ u - y @ v, x @ v + y @ u
    rows = int((abs(u) + abs(v)).sum(axis=1).max())
    assert rows == DATA["fifth_power_bound"] < 640**5
    # All unnormalized projections of K vanish even before rounding.
    assert np.array_equal(c.words(op.diagonal()), np.zeros((3,) * 5))


def test_native_243_words_and_origin():
    a, b = native()
    ref, odd, _, _ = c.prepare()
    rev = np.arange(243).reshape((3,) * 5).T.ravel()
    for rho in (ref, odd):
        before_b = a @ rho @ a.conj().T
        np.testing.assert_allclose(before_b, rho[np.ix_(rev, rev)], rtol=0, atol=1e-14)
        np.testing.assert_allclose(b @ before_b @ b.conj().T, rho, rtol=0, atol=1e-14)
        for initial, gate in [
            (rho, a),
            (before_b[np.ix_(rev, rev)], b[np.ix_(rev, rev)]),
        ]:
            measured = observed(initial, gate)
            assert abs(measured - c.words(rho.diagonal().real)).max() < 1e-14
            if rho is ref:
                assert abs(measured - 1 / 243).max() < 1e-14
    # Controlled changes to the reading destroy flatness.
    assert c.entropy(observed(ref, a, (0, 2))) < log(243) - 0.0009
    omega = np.exp(2j * pi * np.arange(3)[:, None] * np.arange(3) / 3) / np.sqrt(3)
    change = np.kron(np.kron(omega, omega), np.eye(27))
    independent = observed(change.conj().T @ ref @ change, a)
    assert 0.00018861 < abs(independent - 1 / 243).max() < 0.00018862
    # Derivative from the raw 243 bins. Each unchanged arm has two completions.
    coarse = np.array([2, 1, 2])
    counts = coarse[None, :, None, None, None] * coarse[None, None, None, :, None]
    slope = -np.sum((observed(odd, a) - 1 / 243) * np.log(counts / 243))
    assert abs(slope - log(2) / 30) < 1e-14


def test_native_switch_and_held_pulse():
    # Separate unmarked copies. No word measurement before the phase experiment.
    a, b = native()
    ref, _, _, _ = c.prepare()
    x, y = DIGITS[:2] == 0
    # Recording 290's launch colour in this basis would erase the signed
    # pulse on each branch, even if the outcomes were ignored afterwards.
    keep = DIGITS[1][:, None] == DIGITS[1]
    unread = keep * ref
    assert np.array_equal(y[:, None] * unread, unread * y)
    assert abs(y[:, None] * ref - ref * y).max() > 1e-5
    for key, t in (("baseline", 0), ("control", 1)):
        hits = []
        for j in (0, 1, -1):
            visits = a @ (np.exp(1j * (j + t) * pi * x / 6)[:, None] * (b @ a))
            for sign in (1, -1):
                yes = visits[y] * np.exp(1j * sign * pi * y / 6)
                hits.append(np.vdot(yes, yes @ ref).real)
        rates = np.reshape(hits, (3, 2)).T
        stored = DATA["trials"]["reference"][key]
        assert abs(rates - np.asarray(stored) / DATA["unit"]).max() < 1e-11
        signed = rates[1] - rates[0]
        assert abs(signed[2] - signed[1] - t / 720) < 1e-14
    for name, num in (
        ("reference", 1),
        ("opposite", -1),
        ("mixed", 0),
        ("one_in_7", 0),
        ("odd", -6),
    ):
        assert abs(DATA["trials"][name]["H"] / DATA["unit"] - num / 360) < 1e-11
    assert DATA["proper_wait"] is DATA["proper_volume"] is DATA["area"] is None
