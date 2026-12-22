"""Acquire finite observer records on the swapped, clocked native electrical guide."""

from dataclasses import dataclass
from itertools import product
from math import pi
from pathlib import Path

import numpy as np
from scipy.linalg import expm
from scipy.signal import find_peaks

from ...row_20_electric.guard_echo import energy_audit, recurrence, verify

HERE = Path(__file__).resolve().parent
SIGNS = np.array([a * b for a, b in product((1, -1), repeat=2)])
SCOUT_STEPS = 2**16
SCOUT_SHOTS = 2**14
REPEATS = 2**48
RULER_SHOTS = 2**30
TIMER_SIZE = 2**20
ISOLATION = 0.00035
SOURCE_ERROR = 5e-14
LAG = 16
K_LIMIT = 0.50
SEED = 30830201
OFF_TARGET = (TIMER_SIZE * np.sin(ISOLATION / 2)) ** -4
FILTER_ERROR = (2 * TIMER_SIZE / 3 + LAG) * SOURCE_ERROR
FULL = "full"
MASS = "mass"
CONTROL = "reduced_unlike"


@dataclass(frozen=True)
class Panel:
    dimers: int
    arm: str
    duty: float
    unlike: float
    ranks: tuple

    @property
    def key(self):
        return f"{self.arm}_{self.dimers}"


def panels():
    native = verify.UNLIKE_COST
    return (
        Panel(45, FULL, 1, native, (4, 5)),
        Panel(23, FULL, 1, native, (4, 5)),
        Panel(23, MASS, 0.5, native, tuple(range(1, 7))),
        Panel(45, MASS, 0.5, native, tuple(range(1, 12))),
        Panel(45, CONTROL, 0.5, 0.75 * native, tuple(range(1, 8))),
    )


def preparation(duty):
    intra, inter, wait, _ = energy_audit.calendar(duty)
    return (
        ("intra", 1, intra),
        ("link_quarter", 4, inter / 4),
        ("shutter_wait", 4, wait),
        ("swap_quarter", 8, pi / 4),
    )


def native_layer(degrees, parity, dwell, unlike):
    if parity == 0:
        unitary = np.eye(1, dtype=complex)
    else:
        unitary = np.diag(verify.private_wait(degrees[:1], dwell))
    for site in range(parity, len(degrees) - 1, 2):
        pulse = expm(-1j * dwell * native_link(degrees[site : site + 2], unlike))
        unitary = np.kron(unitary, pulse)
    if parity:
        unitary = np.kron(unitary, np.diag(verify.private_wait(degrees[-1:], dwell)))
    return unitary


def native_link(degrees, unlike):
    # Shift both total-two unlike returns. All exchanges and private costs stay fixed.
    adjustment = unlike - verify.UNLIKE_COST
    return verify.blank(degrees) + np.diag((0, adjustment, adjustment, 0))


def echoed_layer(degrees, duty, unlike):
    _, inter, wait, _ = energy_audit.calendar(duty)
    half = native_layer(degrees, 1, inter / 4, unlike)
    phase = verify.private_wait(degrees, wait)
    elementary = phase[:, None] * half
    piece = elementary @ elementary
    swap = native_layer(degrees, 0, pi, unlike)
    return swap @ piece @ swap @ piece


def exact_angles(panel):
    intra, inter, _, _ = energy_audit.calendar(panel.duty)
    return intra, panel.unlike * inter


def column_audit(degrees, panel, r):
    """Derive the compressed action from native word matrices, including changed law."""
    for n in (2, 3, 4):
        rails = degrees[: 2 * n]
        selected, _ = verify.inventory(rails)
        order = echoed_layer(rails, panel.duty, panel.unlike)
        pulse = native_layer(rails, 0, exact_angles(panel)[0], panel.unlike)
        action = order @ pulse
        assert np.max(verify.stock_read(action, selected)) < 1e-23
        unitary = action[np.ix_(selected, selected)]
        strings = np.array(
            [
                recurrence.register_operator(n, i, b)
                for i in range(n)
                for b in (recurrence.Z, recurrence.Y)
            ]
        )
        small = recurrence.heisenberg(n, *exact_angles(panel))
        for i, string in enumerate(strings):
            np.testing.assert_allclose(
                unitary.conj().T @ string @ unitary,
                np.einsum("j,jab->ab", small[i], strings),
                atol=1e-12,
                rtol=0,
            )
    # The independent endpoint action and source decomposition must be well conditioned.
    np.testing.assert_allclose(r.T @ r, np.eye(len(r)), atol=1e-13, rtol=0)


def paired_rows(degrees, panel):
    intra, _, _, _ = energy_audit.calendar(panel.duty)
    z, y = recurrence.Z, recurrence.Y
    flag, _ = verify.inventory(degrees[:2])
    a = native_layer(degrees[:2], 0, intra, panel.unlike)[np.ix_(flag, flag)]
    flag, _ = verify.inventory(degrees[:4])
    b = echoed_layer(degrees[:4], panel.duty, panel.unlike)[np.ix_(flag, flag)]
    source = np.kron(recurrence.X, z)
    receiver = np.kron(y, recurrence.IDENTITY)
    joint = recurrence.two_sign_law
    return np.array(
        [
            joint(a, z, z),
            joint(a, y, z),
            joint(b, receiver, receiver),
            joint(b, source, receiver),
        ]
    )


def clock_rows(degrees, panel):
    flag, _ = verify.inventory(degrees[:2])
    z, y = recurrence.Z, recurrence.Y
    taps = []
    for _, _, dwell in preparation(panel.duty):
        # A separately isolated reference dimer is observed between these appointments.
        u = native_layer(degrees[:2], 0, dwell, panel.unlike)[np.ix_(flag, flag)]
        taps.append(
            [recurrence.two_sign_law(u, z, z), recurrence.two_sign_law(u, y, z)]
        )
    return np.array(taps)


def ruler_rows(ports, degrees, rng):
    """One contact hop is witnessed by an exchanged amount-two record at each rail pair."""
    counts = []
    for index in range(len(ports) - 1):
        u = expm(-1j * native_link(degrees[index : index + 2], verify.UNLIKE_COST) / 16)
        arrival = abs(u[1, 2]) ** 2
        counts.append(
            [rng.binomial(RULER_SHOTS, arrival), rng.binomial(RULER_SHOTS, 0)]
        )
    arrival = np.array(counts)
    return np.stack((RULER_SHOTS - arrival, arrival), axis=-1)


def sign_counts(expected, shots, rng):
    return rng.multinomial(shots, (1 + np.asarray(expected)[..., None] * SIGNS) / 4)


def product_mean(counts):
    return (counts.astype(np.int64) @ SIGNS) / counts.sum(axis=-1)


def scout(counts, width):
    """Locate the counted frequency peaks. The decoder receives no model modes."""
    signs = product_mean(counts)
    window = np.hanning(len(signs))
    size = 16 * len(signs)
    spectrum = 2 * abs(np.fft.rfft(window * signs, n=size)) / window.sum()
    peaks, _ = find_peaks(spectrum, height=0.30 / width, prominence=0.25 / width)
    peaks = peaks[(peaks > 8) & (peaks < size * 0.28 / (2 * pi))]
    # The subdivision improves the tag centering only; these values are never reported as lines.
    left, mid, right = np.log(spectrum[np.array([peaks - 1, peaks, peaks + 1])])
    return (peaks + (left - right) / (2 * (left + right - 2 * mid))) * (2 * pi / size)


def eigensource(r):
    # This evaluates source probabilities, with no eigenphases or profiles passed to the reader.
    ev, v = np.linalg.eigh((r - r.T) / (2j))
    phases = np.arcsin(ev)
    reconstructed = (v * np.exp(1j * phases)) @ v.conj().T
    orthogonal_error = np.linalg.norm(v.conj().T @ v - np.eye(len(v)), 2)
    reconstruction_error = np.linalg.norm(reconstructed - r, 2)
    assert reconstruction_error + 2 * orthogonal_error < SOURCE_ERROR / 2
    assert np.max(abs(phases)) < 0.27  # Positive real part on the entire spectrum.
    return phases, v


def timer_kernel(offset):
    offset = (offset + pi) % (2 * pi) - pi
    return (np.sinc(TIMER_SIZE * offset / (2 * pi)) / np.sinc(offset / (2 * pi))) ** 2


def sender_columns(n):
    return np.array(
        [2 * dimer + leg for dimer in (n // 5, n // 3, n // 2) for leg in (0, 1)]
    )


def filtered_means(n, phases, vectors, tag):
    delta = abs(abs(phases) - tag)
    inside = delta < ISOLATION / 2
    assert inside.sum() == 2
    assert np.min(delta[~inside]) - SOURCE_ERROR / 0.9 >= ISOLATION
    weight = (0.5 * (timer_kernel(phases - tag) + timer_kernel(phases + tag))) ** 2
    held = [weight.mean(), (weight * np.cos(LAG * phases)).mean()]
    assert weight[~inside].max() <= OFF_TARGET
    frame = (vectors * weight) @ vectors.conj().T[:, sender_columns(n)]
    assert np.max(abs(frame.imag)) < 1e-12
    return held, frame.real


def panel_records(degrees, panel):
    # Separate deterministic streams per source, reader, and calibration cohort.
    family = {FULL: 1, MASS: 2, CONTROL: 3}[panel.arm]
    seed = SEED + 1000 * family + panel.dimers
    rngs = [np.random.default_rng(seed + 10000 * i) for i in range(7)]
    r = recurrence.heisenberg(panel.dimers, *exact_angles(panel))
    column_audit(degrees, panel, r)
    phase, vectors = eigensource(r)
    # Same-string future signs, averaged over a separately randomized launch address.
    expected = np.cos(np.arange(SCOUT_STEPS)[:, None] * phase).mean(axis=1)
    time_scout = sign_counts(expected, SCOUT_SHOTS, rngs[0]).astype(np.uint16)
    tags = scout(time_scout, panel.dimers)
    times, space, space_check = [], [], []
    for rank in panel.ranks:
        time_mean, space_mean = filtered_means(
            panel.dimers, phase, vectors, tags[rank - 1]
        )
        times.append(sign_counts(time_mean, REPEATS, rngs[1]))
        space.append(sign_counts(space_mean, REPEATS, rngs[2]))
        space_check.append(sign_counts(space_mean, REPEATS, rngs[6]))
    n = panel.dimers
    motion = np.stack(
        (
            r[2 * (n // 2) + 2 : 2 * (n // 2) + 4, 2 * (n // 2) : 2 * (n // 2) + 2],
            np.zeros((2, 2)),
        )
    )
    return {
        "scout": time_scout,
        "time": np.array(times),
        "space": np.array(space),
        "space_check": np.array(space_check),
        "coupling": rngs[3].multinomial(REPEATS, paired_rows(degrees, panel)),
        "clock": rngs[4].multinomial(REPEATS, clock_rows(degrees, panel)),
        "handoff": sign_counts(motion, REPEATS, rngs[5]),
    }


def acquire():
    ports, degrees = verify.certify_route()
    records = {"ruler": ruler_rows(ports, degrees, np.random.default_rng(SEED))}
    for panel in panels():
        records.update(
            {
                f"{panel.key}_{name}": bank
                for name, bank in panel_records(degrees, panel).items()
            }
        )
    return records
