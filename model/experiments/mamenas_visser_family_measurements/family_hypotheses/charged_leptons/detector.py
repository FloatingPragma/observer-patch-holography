"""Finite charged/neutral channels, the driven battery lift, and complete records."""

from dataclasses import dataclass

import numpy as np
from scipy.linalg import expm

MESH = 64
CUTS = (96, 192)
G = 0.04
SHOTS = 2**20
ALPHA = 0.01
COMPARISONS = 65536
DELAY = 1.5
RESOLUTION = 1 / 64
BATTERY = 2.0


@dataclass
class Panel:
    kept: np.ndarray
    refused: np.ndarray


def energies(z):
    return -MESH * np.angle(z)


def mode_menu(z, grid, extend):
    energy = energies(z)
    gaps = [
        (high, low, float(energy[high] - energy[low]))
        for high in range(3)
        for low in range(3)
        if energy[high] - energy[low] > 1.0e-12
    ]
    modes = np.r_[grid, [gap for _, _, gap in gaps]] if extend else grid.copy()
    return np.r_[0.0, modes], gaps


def cold_starts():
    return [(i, 0) for i in range(3)]


def driven(z, omega, cuts, smooth=False):
    """Apply the pulsed bright-mode vertex; commit each refusal to a distinct time flag."""
    n = len(omega) - 1
    amps = np.zeros((3, n + 1, 3), dtype=complex)
    amps[:, 0] = np.eye(3)
    lost = np.zeros_like(amps.real)
    loss = (1 - abs(z) ** 2)[:, None, None].clip(0, 1)
    free = z[:, None] * np.exp(-1j * omega / MESH)[None, :]
    root = np.sqrt(n)
    identity = np.eye(3)
    common = np.ones((3, 3)) / 3
    phases = np.full(MESH * max(cuts), G / MESH)
    if smooth:
        if len(cuts) != 1:
            raise ValueError("each smooth pulse has its own terminal time")
        phases *= (
            np.sqrt(8 / 3)
            * np.sin(np.pi * (np.arange(len(phases)) + 0.5) / len(phases)) ** 2
        )
    output = {}
    for tick, angle in enumerate(phases, start=1):
        lost += loss * abs(amps) ** 2
        amps *= free[:, :, None]
        vacuum = amps[:, 0, :].copy()
        bright = amps[:, 1:, :].sum(axis=1) / root
        cosine = np.cos(angle) * identity + (np.cos(2 * angle) - np.cos(angle)) * common
        sine = -np.sin(angle) * identity + (np.sin(2 * angle) + np.sin(angle)) * common
        amps[:, 0] = cosine @ vacuum - 1j * sine @ bright
        amps[:, 1:] += ((cosine - identity) @ bright - 1j * sine @ vacuum)[
            :, None, :
        ] / root
        if tick % MESH == 0 and tick // MESH in cuts:
            output[tick // MESH] = Panel(abs(amps) ** 2, lost.copy())
    return output


def passive(z, omega, starts):
    """Project the same constant vertex onto equal total-energy matrix elements."""
    ec = energies(z)
    energy = ec[:, None] + omega
    connections = [
        ((i, 0), (j, b))
        for i in range(3)
        for j in range(3)
        if i != j
        for b in range(1, len(omega))
        if omega[b] == ec[i] - ec[j]
    ]
    channels = sorted(set(starts).union(c for edge in connections for c in edge))
    idx = {channel: k for k, channel in enumerate(channels)}
    h = np.zeros((len(channels), len(channels)))
    for a, b in connections:
        h[idx[a], idx[b]] = h[idx[b], idx[a]] = G / np.sqrt(len(omega) - 1)
    bare = np.array([energy[c] for c in channels])
    vertex = expm(-1j * h / MESH)
    commutator = np.max(abs((bare[:, None] - bare[None, :]) * vertex))
    free = np.array([z[j] * np.exp(-1j * omega[k] / MESH) for j, k in channels])
    step = vertex * free
    amps = np.eye(len(channels), dtype=complex)[:, [idx[a] for a in starts]]
    loss = (1 - abs(free) ** 2).clip(0, 1)[:, None]
    lost = np.zeros_like(amps.real)
    output = {}
    for tick in range(1, MESH * max(CUTS) + 1):
        lost += loss * abs(amps) ** 2
        amps = step @ amps
        if tick % MESH == 0 and tick // MESH in CUTS:
            panels = []
            for narrow in (abs(amps) ** 2, lost):
                full = np.zeros((3, len(omega), len(starts)))
                for column, q in zip(narrow, channels, strict=True):
                    full[q] = column
                panels.append(full)
            output[tick // MESH] = Panel(*panels)
    return output, {
        "resonant_connections": [[list(a), list(b)] for a, b in connections],
        "unitary_commutator_largest_component": float(commutator),
        "resonance_rule": "pair frequency equals the same-clock parent minus daughter beat",
    }


def joint_pointer_probabilities(panel, energy, omega, start, col, meter):
    i, b = start
    bare = energy[:, None] + omega
    battery_levels = BATTERY + bare[i, b] - bare
    if (
        np.min(battery_levels) < 0
        or DELAY * np.max(abs(BATTERY - battery_levels)) >= np.pi
    ):
        raise ValueError("ambiguous signed work pointer or invalid store")
    y = np.sin(DELAY * (BATTERY - battery_levels)) if meter else np.zeros_like(bare)
    if meter:
        # Differences below this scale are the exactly matched beat arithmetic.
        y[abs(bare[i, b] - bare) < 1.0e-12] = 0.0
    pointers = np.stack([(1 + y) / 2, (1 - y) / 2], axis=-1)
    p = (
        np.stack([panel.kept[:, :, col], panel.refused[:, :, col]])[:, :, :, None]
        * pointers
    )
    if np.min(p) < -1.0e-12 or abs(p.sum() - 1.0) > 2.0e-9:
        raise ArithmeticError(
            "The charged, neutral and refusal instruments lost an outcome"
        )
    return p


def terminal_records(panel, z, omega, starts, rng, meter=True):
    en = energies(z)
    records = []
    bins = (omega > 0).astype(int) + (omega >= RESOLUTION).astype(int)
    for col, start in enumerate(starts):
        p = joint_pointer_probabilities(panel, en, omega, start, col, meter)
        flat = p.ravel().clip(0, None).round(14)
        raw = rng.multinomial(SHOTS, flat / flat.sum()).reshape(p.shape)
        grouped = np.stack(
            [raw[:, :, bins == k, :].sum(axis=2) for k in range(3)], axis=2
        )
        if grouped.sum() != SHOTS:
            raise ArithmeticError("incomplete source history")
        records.append(
            {
                "start_tag_mode": list(start),
                "accepted_refused__tag__no_soft_resolved__Yplus_minus": grouped.tolist(),
                "mode_counts_including_refusals": raw.sum(axis=(0, 1, 3)).tolist(),
            }
        )
    return records


def estimate(counts):
    n = int(sum(counts))
    if n == 0:
        return {"shots": 0, "signed_mean": None, "interval": None}
    value = (int(counts[0]) - int(counts[1])) / n
    error = np.sqrt(2 * np.log(2 * COMPARISONS / ALPHA) / n)
    return {
        "shots": n,
        "signed_mean": value,
        "interval": [max(-1.0, value - error), min(1.0, value + error)],
    }


def inspect(records, order, hot):
    """Use the input order established by the stations' standing spectra."""
    light, _, _ = order
    radius = np.sqrt(np.log(2 * COMPARISONS / ALPHA) / (2 * SHOTS))
    edges, upward, absorptions = {}, None, {}
    for row in records:
        i, mode = row["start_tag_mode"]
        tags = np.array(row["accepted_refused__tag__no_soft_resolved__Yplus_minus"])[0]
        if mode == 0:
            for j in range(3):
                if i != j:
                    rate = tags[j, 2].sum() / SHOTS
                    edges[f"{i}>{j}"] = {
                        "fraction": rate,
                        "interval": [max(0.0, rate - radius), min(1.0, rate + radius)],
                    }
            if i == light:
                upward = estimate(tags[list(order[1:]), 2].sum(axis=0))
                upward["fraction_of_launches"] = upward["shots"] / SHOTS
        elif hot:
            destination = hot[(i, mode)]
            e = estimate(tags[destination, 0])
            absorptions[f"{i}>{destination}"] = {
                **e,
                "fraction_of_launches": e["shots"] / SHOTS,
            }
    return {
        "resolved_emission_edges": edges,
        "light_uphill_resolved_pair": upward,
        "resonant_absorption": absorptions,
    }
