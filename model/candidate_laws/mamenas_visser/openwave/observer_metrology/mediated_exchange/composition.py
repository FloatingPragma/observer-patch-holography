"""Two successive original-start exchanges and a same-code central-clock comparison."""

import math
from itertools import pairwise

import numpy as np
from model.candidate_laws.mamenas_visser import candidate as law
from model.executable_model import carrier
from ...row_31.central_probe.field import matched_age
from ...row_31.spectral_audit.source_check import exchange
from ..booking_calibration.banks import public_setting, triplet_turn
from ..booking_calibration.orbital import receiver
from .instrument import PILOTS, SEEDS, draw

PREFIX_STARTS = 2**38
FIELD_SHOTS = 2**50


def odd_bond(n, a, b):
    v = np.eye(n)[:, a] - np.eye(n)[:, b]
    return np.outer(v, v) / 2


def two_bonds(station, seed):
    """An ordinary rim triangle with the same fresh M,R,H supplied on each gate."""
    for port in (1, 5, 7):
        assert port in carrier.cell().neighbours[0]
    seq = ((0, 1), (1, 2))
    start = np.eye(3)[:, 0]
    states = seed, seed + 1
    readings = {}
    for mode, offset in zip(("balanced", "conjugate"), states, strict=True):
        run = station["modes"][mode]
        z = np.exp(1j * run["angular_calibration"]["circular_phase"])
        even = (z + 1) / 12
        odd = (z - 1) / 12
        # 'yes' includes both live minus flags and the intact auxiliary return.
        # The 1/9 in the amplitude accounts for both independent self-ready tests.
        v = start.astype(complex)
        failed = []
        vac = 1.0
        for a, b in seq:
            p = np.vdot(v, v).real
            h = odd_bond(3, a, b)
            matrix = (even * np.eye(3) + (odd - even) * h) / 9
            v = matrix @ v
            passed = np.vdot(v, v).real
            failed.extend([p * 80 / 81, p / 81 - passed])
            vac *= even / 9
        rng = np.random.default_rng(offset + 7100)
        # Measure on the one-mark material. This basis compares the two paths
        # into the final distinct exit ports. All other dispositions are retained.
        results = {}
        for axis, phase in (("X", 1), ("Y", 1j)):
            plus, minus = [
                (np.eye(3)[:, 1] + s * phase * np.eye(3)[:, 2]) / math.sqrt(2)
                for s in (1, -1)
            ]
            probs = [
                abs(np.vdot(plus, v)) ** 2,
                abs(np.vdot(minus, v)) ** 2,
                abs(v[0]) ** 2,
            ]
            results[axis] = draw(rng, PREFIX_STARTS, [*failed, *probs])
        readings[mode] = {
            "phase": float(np.angle(z)),
            "ramsey_exit_1_2": results,
            "original_two_return_probability": float(np.vdot(v, v).real),
            "vacuum_two_return_probability": abs(vac) ** 2,
        }
    return readings


def route_identity(geometries, stations):
    exchange()  # Full live sign projectors and the nine-dimensional data × hole isometry.
    used = set()
    hands = set()
    for geom in geometries.values():
        for route in geom["edges"]:
            a, b = route["data"]
            path = route["mediator_out_then_retrace"]
            used.update(pairwise([a, *path, b]))
            hands.add(tuple(route["hand_seam"]))
    for edge in used:
        np.testing.assert_array_equal(triplet_turn(edge, 0.0), np.eye(3))
    maximum = 0.0
    for station in stations.values():
        for mode in ("balanced", "conjugate", "fine_clock", "odd_energy_read"):
            setting = station["modes"][mode]["angular_calibration"]
            s = setting["observed_s"]
            for edge in hands:
                actual = receiver(edge, s) ** setting["turns"]
                if mode == "conjugate":
                    actual = actual.conjugate()
                maximum = max(
                    maximum, abs(actual - np.exp(1j * setting["circular_phase"]))
                )
    assert maximum < 1e-12
    return {
        "native_move_or_live_edges": sorted(used),
        "native_hand_seams": sorted(hands),
        "maximum_transported_clock_discrepancy": maximum,
    }


def moving_sources(gates, geometries):
    board = carrier.federation(0)
    profile, k, t, terms, error = matched_age(board)
    local = {}
    for n, geo in geometries.items():
        sites = geo["hosts"]
        edges = [
            (
                x,
                min(
                    y
                    for y in board.neighbours[x]
                    if y // 12 == x // 12 and y not in sites
                ),
            )
            for x in sites
        ]
        labs = {}
        for seed in SEEDS:
            rng = np.random.default_rng(seed + n + 11681)
            cal = gates["stations"][str(seed)]["modes"]["balanced"][
                "angular_calibration"
            ]
            z = np.exp(1j * cal["circular_phase"])
            ratio = (z - 1) / (z + 1)
            sweep = np.eye(n, dtype=complex)
            for j in range(n):
                sweep = (np.eye(n) + (ratio - 1) * odd_bond(n, j, (j + 1) % n)) @ sweep
            arms = {}
            # The same moving mark is coherently compared with a vacuum arm.
            # A local Y/X meter reads its overlap with the announced input
            # on this single exposure, before any rare long sweep is attempted.
            for name, hs in (
                ("central", profile[sites]),
                ("uniform", np.full(n, 1 / board.n)),
            ):
                monitors = []
                zs = []
                for edge, h in zip(edges, hs, strict=True):
                    counts = [
                        int(rng.binomial(PILOTS, p)) for p in (h * (1 - h), 0.0, h / 2)
                    ]
                    setting = public_setting(counts, PILOTS)
                    ph = receiver(edge, setting)
                    zs.append(ph)
                    monitors.append(
                        {
                            "input_minus_AA_BB_AB": counts,
                            "setting": setting,
                            "phase": float(np.angle(ph)),
                        }
                    )
                amp = np.mean(zs)
                signed = {}
                for axis, v in (("X", amp.real), ("Y", amp.imag)):
                    keep = (1 + abs(amp) ** 2) / 2
                    signed[axis] = draw(
                        rng, FIELD_SHOTS, [(keep + v) / 2, (keep - v) / 2, 1 - keep]
                    )
                transfer = sweep @ np.diag(zs)
                spec = np.linalg.eigvals(transfer)
                arms[name] = {
                    "pilot_banks": monitors,
                    "wave_clock_original_XY": signed,
                    "input_wave_overlap": amp,
                    "predicted_full_sweep_phase_and_modulus": sorted(
                        [[float(np.angle(a)), abs(a)] for a in spec]
                    ),
                }
            labs[seed] = arms
        local[n] = {
            "host_edges": edges,
            "labs": labs,
            "uniform_wave": True,
            "balanced_full_sweep_vacuum_log10_original_probability": n
            * math.log10(1 / 5832),
        }
    return {
        "age": t,
        "menu": k,
        "age_error": error,
        "source_only_shots": FIELD_SHOTS,
        "two_gate_raw_starts": PREFIX_STARTS,
        "moving_ring": local,
        "two_gate_observed": {
            n: two_bonds(gates["stations"][str(n)], n) for n in SEEDS
        },
        "physical_routes": route_identity(geometries, gates["stations"]),
    }
