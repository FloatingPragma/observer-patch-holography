"""Direct trial signs, spectral control and independent central geometric normalization."""

import json
from math import atanh, pi, sqrt, tanh

import numpy as np

from . import mark_tail as m
from ..row_27 import probe_change as pilot
from ...dynamics import Sector


def test_joint_turn():
    words = Sector([(0, 1), (2, 3), (1, 2)], {0: 1, 1: 2, 2: 1, 3: 3}, [0, 0, 0])
    rng = np.random.default_rng(227)
    launch = rng.normal(size=len(words.words)) + 1j * rng.normal(size=len(words.words))
    launch /= np.linalg.norm(launch)

    def pack(amps):
        out = np.zeros((1, 4, 4), complex)
        for word, z in zip(words.words, amps, strict=True):
            out[0, word.index(2), word.index(3)] = z
        return out

    x = pack(launch)
    for step in range(6):
        m.layer(x, step % 2)
        np.testing.assert_allclose(
            x, pack(words.evolve(step + 1, launch)), atol=4e-14, rtol=0
        )


def direct(profile, source_offset, half, phase):
    """Evolve both signed preparations, including the blocked phase and all spectator paths."""
    z = pilot.launch(profile)
    for step in range(2 * (half + source_offset) - 1, -1, -1):
        z = pilot.advance(z.conj(), step, step + 1).conj()
    total = 0j
    for i, weight in enumerate(profile, pilot.START):
        for sign in (-1, 1):
            # Here the sender can be occupied by 2, and G fixes it.
            raw = pilot.rotate(z, i, sign * pi / 4)
            raw[i, pilot.EMPTY] *= (1 - 1j * sign) / sqrt(2)
            raw = pilot.advance(raw, 0, 4 * half, contact=phase)
            total += (
                sign
                * weight
                * sum(
                    c * pilot.signs(raw, j) for j, c in enumerate(profile, pilot.START)
                )
                / 2
            )
    return total


def test_actual_signed_launch_and_read():
    for phase in (1, 1j):
        shape = np.array([-1, 0, 1])
        pair = m.arm(0, 2, shape, phase) * m.arm(1, 2, shape, phase)
        for k, offset in enumerate(shape):
            early = [
                direct(f, offset, 2, phase) for f in (m.marks.guide.E, m.marks.guide.D)
            ]
            np.testing.assert_allclose(
                -early[0] * early[1], pair[k, k], atol=2e-14, rtol=0
            )


def test_return_signs():
    receipt = json.loads(m.OUT.read_text())
    for h, row in zip((20, 30, 16), receipt["trials"], strict=True):
        run = m.response(row["n"], row["width"], h)
        assert run["unit_imag"] < -1e-7
        assert abs(run["blank_imag"]) < 1e-14
        for key in ("energy", "tail_slope", "norm", "per_mass", "unit_imag"):
            np.testing.assert_allclose(row[key], run[key], rtol=2e-8, atol=3e-13)
        assert run["early"] < 0.5 - row["width"] < 0.5 + row["width"] < run["late"]
    control = m.response(160, 1 / 80, 20, 1j)
    assert control["tail_slope"] > 0.2
    np.testing.assert_allclose(
        control["tail_slope"], receipt["changed_contact"]["tail_slope"], rtol=1e-8
    )


def test_spherical_potential_and_finite_receiver():
    rows = json.loads(m.OUT.read_text())["trials"]
    for row in rows:
        r = row["radius"]

        def potential(mu):
            y = r + mu  # arbitrary shift of the sampling address
            f = 1 - y * y - 2 * mu / y
            df = -2 * y + 2 * mu / y**2
            d2f = -2 - 4 * mu / y**3
            curvature = -d2f - 4 * df / y + 2 * (1 - f) / y**2
            return f * (df / y + curvature / 6)

        h = 2e-7
        np.testing.assert_allclose(
            (potential(h) - potential(-h)) / (2 * h), row["per_mass"], rtol=1e-8
        )
        # Integrate 2 sech²(x)/tanh³(x) on the finite Dirichlet overlap.
        x = atanh(r)
        eps = 1e-5 * r
        value = (1 / tanh(x - eps / 2) ** 2 - 1 / tanh(x + eps / 2) ** 2) / tanh(eps)
        np.testing.assert_allclose(value, row["per_mass"], rtol=2e-9)


def shared_instruments(profile, half, shape):
    """All binary words reached by actual kicks and early projective results."""
    # The one-2 inputs need at most two flipped sites after a single early operation.
    n, tap = m.marks.guide.geometry(int(2 * half + max(map(abs, shape)) + 1))
    words = [0] + [1 << i for i in range(n)]
    words += [(1 << i) + (1 << j) for i in range(n) for j in range(i)]
    index = {x: i for i, x in enumerate(words)}
    w = np.array(words)
    # Use an extra permanently empty slot for signs outside the retained sectors.
    count = len(w)
    sites = range(tap, tap + 4)
    flips = np.array(
        [[index.get(x ^ (1 << i), count) for x in words] + [count] for i in sites]
    )
    swaps = []
    for i in range(n - 1):
        change = ((w >> i) ^ (w >> (i + 1))) & 1
        swaps.append([index[x] for x in w ^ (change * (3 << i))] + [count])

    def advance(z, reverse=False):
        a = (1 + 1j if reverse else 1 - 1j) / 2
        for first in (1, 0) if reverse else (0, 1):
            for i in range(first, n - 1, 2):
                z = a * z + (1 - a) * z[swaps[i]]
        return z

    initial = np.zeros(count + 1, complex)
    initial[[index[1 << i] for i in sites]] = profile
    arms = []
    for offset in shape:
        v = initial
        for _ in range(half + offset):
            v = advance(v, True)
        arms.append(v)
    arms = np.stack(arms, axis=1)
    answers = []
    for kick in (True, False):
        result = 0
        for weight, flip in zip(profile, flips, strict=True):
            for s in (1, -1):
                # Half the difference of kicked means or the signed joint frequencies.
                x = (
                    (arms - 1j * s * arms[flip]) / 2
                    if kick
                    else (arms + s * arms[flip]) / 2
                )
                for _ in range(2 * half):
                    x = advance(x)
                result += (
                    s
                    * weight
                    * x.conj().T
                    @ sum(c * x[f] for c, f in zip(profile, flips, strict=True))
                )
        answers.append(result)
    return answers


def test_shared_signed_early_measurement_and_transfer():
    half = 3
    shape = np.array([-1, 0, 1])
    ke, pe = shared_instruments(m.marks.guide.E, half, shape)
    kd, pd = shared_instruments(m.marks.guide.D, half, shape)
    pair = m.arm(0, half, shape, shared=True) * m.arm(1, half, shape, shared=True)
    np.testing.assert_allclose(
        ke * pd + pe * kd, (pair - pair.conj().T) / (2j), atol=3e-14, rtol=0
    )
    saved = json.loads(m.OUT.read_text())["shared"]
    for h, case in zip((20, 30, 16), saved, strict=True):
        actual = m.response(case["n"], case["width"], h, shared=True)
        np.testing.assert_allclose(
            actual["tail_slope"], case["tail_slope"], atol=2e-10, rtol=1e-8
        )
    assert saved[0]["tail_slope"] < 0 < saved[2]["tail_slope"]


def test_canonical_commutator_and_order():
    # With the two endpoint scale factors stripped, the commutator times 8π
    # acts as 4 δ′. Test a function with both even and odd parts at contact.
    w = m.marks.blank()
    for n in (160, 960):
        k = np.arange(-10, 11)
        s = k / n
        ordered = np.where(k < 0, w[abs(k)].conj(), w[abs(k)])
        comm = 16 * pi * (n / (2 * np.sqrt(pi))) ** 2 * ordered.imag
        acted = comm @ (1 + 3 * s + 2 * s**2) / n
        np.testing.assert_allclose(acted, -12, atol=1e-10, rtol=0)
