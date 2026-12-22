"""An aged material tag source setting three independent comparison banks at each host."""

import math
from itertools import pairwise

import numpy as np
from model.executable_model import carrier
from .banks import IDENTITY, public_setting, triplet_turn
from ...row_31.central_probe.field import host_layers, matched_age
from ...row_31.central_probe.instrument import radial_path

PILOTS = 2**50
SHOTS = 2**38
SEEDS = (312657, 312671)


def receiver(edge, setting):
    """Calibrate an axis and circular analyzer from the actual ordinary rotation."""
    matrix = triplet_turn(edge, setting)
    skew = matrix - matrix.T
    axis = np.array([skew[2, 1], skew[0, 2], skew[1, 0]])
    if np.linalg.norm(axis) == 0:
        np.testing.assert_array_equal(matrix, IDENTITY)
        return 1.0 + 0.0j
    axis /= np.linalg.norm(axis)
    horizontal = np.cross(axis, IDENTITY[np.argmin(abs(axis))])
    horizontal /= np.linalg.norm(horizontal)
    mark = (horizontal + 1j * np.cross(axis, horizontal)) / math.sqrt(2)
    adapter = np.column_stack([axis, mark, mark.conj()])
    z = np.vdot(mark, matrix @ mark)
    np.testing.assert_allclose(
        adapter.conj().T @ matrix @ adapter, np.diag([1, z, z.conjugate()]), atol=2e-14
    )
    return z


def poles(base, basis, g):
    values = np.linalg.eigvals(basis.T @ base @ (g[:, None] * basis))
    alive = values[abs(values) > 1e-9]
    ordered = alive[np.argsort(np.angle(alive))]
    radii = abs(ordered)
    width = 2 * np.arcsin(np.clip((1 - radii) / (2 * np.sqrt(radii)), 0.0, 1.0))
    return np.column_stack((np.angle(ordered), radii, width))


def compare(source, uniform):
    # The source-free clock is the longest-lived mode of the actual uniform control.
    ref = uniform[np.argmax(uniform[:, 1]), 0]
    detuning = source[:, 0] - ref
    ground = min(detuning)
    narrow = (detuning < 0) & (-detuning > source[:, 2])
    return {
        "reference": ref,
        "deepest": ground,
        "deepest_width": source[np.argmin(detuning), 2],
        "resolved_indices": np.flatnonzero(narrow),
        "resolved_detunings": detuning[narrow],
        "held_targets": [
            {
                "n": n,
                "target": ground / n**2,
                "nearest_gap": min(abs(detuning - ground / n**2)),
                "nearest_resolved_gap": min(
                    abs(detuning[narrow] - ground / n**2), default=None
                ),
            }
            for n in (2, 3)
        ],
    }


def mode_clock(base, basis, g, gauge, wait, rng):
    transfer = base * g[None, :]
    vals, vecs = np.linalg.eig(basis.T @ transfer @ basis)
    i = np.argmax(abs(vals))
    # The commissioned one-step frequency fixes the branch used by the late reader.
    accumulated_phase = wait * np.angle(vals[i] * np.exp(-1j * gauge))
    prepared = basis @ vecs[:, i]
    prepared /= np.linalg.norm(prepared)
    received = np.linalg.matrix_power(transfer, wait) @ prepared
    returned = np.vdot(prepared, received)
    fringe = returned * np.exp(-1j * wait * gauge)
    admitted = np.vdot(received, received).real
    selected = (1 + abs(returned) ** 2) / 2
    counts = {}
    for axis, val in (("X", fringe.real), ("Y", fringe.imag)):
        p = np.array(
            [
                (selected + val) / 2,
                (selected - val) / 2,
                (admitted - abs(returned) ** 2) / 2,
                (1 - admitted) / 2,
            ]
        )
        assert min(p) > -3e-11 and abs(p.sum() - 1) < 1e-12
        counts[axis] = rng.multinomial(SHOTS, p.clip(0) / p.clip(0).sum()).tolist()
    record = {
        "wait": wait,
        "reference_phase_per_cycle": gauge,
        "calibrated_mode_index": int(i),
        "projector_first_port_weight": abs(prepared[0]) ** 2,
        "XY_plus_minus_other_refusal": counts,
        "signed_return": fringe,
    }
    if abs(accumulated_phase) >= math.pi:
        # Keep the raw fringe from a changed clock even if the registered branch no longer unwraps it.
        record["enrolled_phase_alias"] = True
    return record


def bank(geometry, profile, base, basis, rng=None, mutate=False):
    zz, monitors = [], []
    for edge, h in zip(geometry, profile, strict=True):
        minus = (h * (1 - h), 0.0, h / 2)
        if rng is None:
            s = math.sqrt(2) * h
        else:
            counts = [int(rng.binomial(PILOTS, v)) for v in minus]
            s = public_setting(counts, PILOTS)
        if mutate:
            s = 0.0
        z = receiver(edge, s)
        zz.append(z)
        if rng is not None:
            monitors.append(
                {
                    "minus_AA_BB_AB": counts,
                    "independent_tag_count": int(rng.binomial(PILOTS, h)),
                    "posted_s": s,
                    "parked_Y_plus": int(rng.binomial(SHOTS, (1 + z.imag) / 2)),
                }
            )
    g = np.array(zz)
    modes = poles(base, basis, g)
    out = {"local_phase": np.angle(g), "poles_phase_radius_HWHM": modes}
    if rng is not None:
        out["complete_banks"] = monitors
        impulse = np.eye(len(g), dtype=complex)[:, 0]
        out["mobile"] = {}
        for tick in range(1, 7):
            impulse = base @ (g * impulse)
            if tick not in (1, 3, 6):
                continue
            admitted = np.vdot(impulse, impulse).real
            amplitude = impulse[0]
            returned = abs(amplitude) ** 2
            success = (1 + returned) / 2
            outcomes = {}
            for axis, signal in (("X", amplitude.real), ("Y", amplitude.imag)):
                p = np.array(
                    [
                        (success + signal) / 2,
                        (success - signal) / 2,
                        (admitted - returned) / 2,
                        (1 - admitted) / 2,
                    ]
                )
                assert min(p) > -2e-13 and abs(p.sum() - 1) < 2e-13
                outcomes[axis] = rng.multinomial(
                    SHOTS, p.clip(0) / p.clip(0).sum()
                ).tolist()
            out["mobile"][str(tick)] = {
                "signed_return": amplitude,
                "XY_plus_minus_other_refusal": outcomes,
            }
    return out, modes


def acquire(mutate=False):
    tables = {}
    for board in (carrier.cell(), *(carrier.federation(i) for i in range(3))):
        tags, menus, age, terms, error = matched_age(board)
        path = radial_path(board)
        assert all(b in board.neighbours[a] for a, b in pairwise(path))
        hosts = path[1:]
        geometry = [
            (
                a,
                min(
                    b
                    for b in board.neighbours[a]
                    if b not in path and b // 12 == a // 12
                ),
            )
            for a in hosts
        ]
        base, basis = host_layers(path)
        gauge = np.angle(receiver(geometry[0], math.sqrt(2) / board.n))
        data = {}
        for seed in (None, *SEEDS):
            rng = (
                np.random.default_rng(seed + board.cells) if seed is not None else None
            )
            source, a = bank(geometry, tags[hosts], base, basis, rng, mutate)
            uniform, b = bank(
                geometry, np.full(len(hosts), 1 / board.n), base, basis, rng, mutate
            )
            if rng is not None:
                # A separate RNG preserves the previously acquired pilot and impulse records.
                hands = np.random.default_rng(seed + board.cells + 900001)
                for arm in (source, uniform):
                    arm["late_mode_clock"] = mode_clock(
                        base,
                        basis,
                        np.exp(1j * arm["local_phase"]),
                        gauge,
                        256 if board.cells == 1 else 4096,
                        hands,
                    )
            data[str(seed or "mean")] = {
                "source": source,
                "uniform": uniform,
                "comparison": compare(a, b),
            }
        tables[str(board.cells)] = {
            "age_offers": age,
            "menu": menus,
            "bounded_tag_error": error,
            "chebyshev_order": terms,
            "route": path,
            "exposure_edges": geometry,
            "local_tag_probabilities": tags[hosts],
            "n_ports": board.n,
            "runs": data,
        }
    return {
        "pilots_per_bank": PILOTS,
        "parked_and_mobile_shots": SHOTS,
        "lab_seeds": SEEDS,
        "boards": tables,
    }
