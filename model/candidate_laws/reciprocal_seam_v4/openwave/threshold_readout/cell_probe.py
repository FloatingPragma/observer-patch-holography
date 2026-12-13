"""Fixed electric pulses, coherent routing, and a terminal two-copy test."""

from math import sin

import numpy as np

from ...research.free_records.box import cli
from . import end_probe as e

CELLS = 5
PITCHES = (0, 11 / 9, 12 / 9, -11 / 9, -12 / 9)
PASS = (sin(1 / 18) / CELLS) ** 2


def arms(s, ix, a):
    """Undo each arm phase using only two interference rates outside its cell."""
    odd, raw, receipts = [], [], []
    for j in range(CELLS):
        # A positive unit on entry and a negative unit on exit.
        offset = np.diff(np.eye(CELLS, dtype=int)[j])
        h = 2 * ((j + 1) % CELLS)
        corrected, bare, ports = [], [], []
        for sign in (1, -1):
            u = e.pulse(s, ix, sign * offset)
            # The sharp launch h can move inside its own cell during A.
            q = [
                float(np.linalg.norm((a[:, h] + z * u[:, h]) / 2) ** 2)
                for z in (1, -1j)
            ]
            overlap = (2 * q[0] - 1) + 1j * (2 * q[1] - 1)
            assert abs(abs(overlap) - 1) < 1e-13
            corrected.append(u * overlap.conjugate() / abs(overlap))
            bare.append(u)
            ports.append(q)
        receipts.append(dict(outside=e.waves.PATH[h], plus_minus=ports))
        odd.append((corrected[0] - corrected[1]) / 2)
        raw.append((bare[0] - bare[1]) / 2)
    return np.array(odd), np.array(raw), receipts


def trial(matrix, b, k, bank, reference):
    """One Fourier port, followed by antisymmetric comparison in the full basis."""
    phases = np.exp(-1j * k * np.arange(CELLS))
    selected = b @ np.einsum("j,jxy->xy", phases, matrix) @ bank / CELLS
    return np.stack(
        [np.sum(abs(selected) ** 2, axis=0), e.odd(selected, reference)], axis=1
    )


def panel(links, f):
    s, ix, outside, ray = e.guide(links, f)
    a, b = e.end.neutral.layers(s, ix)
    odd, bare, ports = arms(s, ix, a)
    other = (-1) ** np.arange(10) * ray
    probes = np.column_stack((ray, other))
    delay = b @ a @ probes
    point, next_cell = np.eye(10)[-3::2]
    pair = (point + next_cell) / np.sqrt(2)
    bank = np.column_stack((probes, delay, point, pair))
    reference = b @ a @ bank
    profile = (abs(bank.T) ** 2).reshape(-1, CELLS, 2).sum(axis=2)
    rows = []
    for k in PITCHES:
        obs = trial(odd, b, k, bank, reference)
        np.testing.assert_allclose(obs[:, 0], PASS, rtol=0, atol=1e-15)
        rows.append(
            dict(
                k=k,
                pass_joint=obs.tolist(),
                uncorrected=trial(bare, b, k, bank, reference)[0].tolist(),
            )
        )
    # If the controller kept a readable copy of j, alternatives add as rates.
    erased = sum(e.odd(b @ op @ bank / CELLS, reference) for op in odd)
    return dict(
        f=f,
        exterior=outside,
        calibration=ports,
        profiles=profile.tolist(),
        delay_odd=e.odd(probes, delay).tolist(),
        marked_joint=erased.tolist(),
        observations=rows,
    )


def read(mounted=False):
    links = e.waves.wiring(mounted)
    return dict(
        release=e.waves.step.s.RELEASE,
        level=4,
        seed=e.waves.step.s.SEED,
        manifest_sha256=e.waves.step.PIN,
        archive_sha256=e.waves.step.DIGEST,
        path=list(e.waves.PATH),
        returns=e.loops(links),
        order=[
            "mode",
            "flipped",
            "mode_after_sweep",
            "flipped_after_sweep",
            "point",
            "adjacent",
        ],
        counts=2,
        delay_counts=2,
        panels=[panel(links, f) for f in (7, -10, 0)],
    )


if __name__ == "__main__":
    cli(read, __file__)
