"""Compare a charge crossing on six closed cuts of the isolated Level 1 repair.

Historical replay of the registered December 1 preparation. Its material detector and archive identifiers belong to that acquisition.
"""

import argparse
from hashlib import sha256
from itertools import product
import json
from math import log, pi, sqrt
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import sympy as sp

from model.experiments.joined_seam.replay import (
    DOUBLE,
    LOADS,
    VACANT,
    WEAK_DOWN,
    WEAK_UP,
    charged_write,
)
from ....experiments.neutral_current.native_preparation import (
    NativePreparation,
    build_table,
)
from ...row_02.herald import quiet_return, require
from ..isolated_pair import PARTNER, SEED as SOURCE_SEED, SOURCE
from ..regional_moments import calibrated_turns


HERE = Path(__file__).resolve().parent
SHOTS = 16384
SEED = 202612020151


def cut_survey(native, rows):
    """Check both oriented receipts and record each cut before detector sampling."""
    depth = rows[:, 8:14].copy().view("<u2")
    services = []
    for left, peers in enumerate(native.graph):
        for slot, right in enumerate(map(int, peers)):
            if left >= right:
                continue
            back = int(native.reverse[left, slot])
            direct, reverse = int(rows[left, 4 + slot]), int(rows[right, 4 + back])
            require(
                native.graph[right, back] == left
                and depth[left, slot] == depth[right, back]
                and reverse
                == ((direct & 0xF0) | (direct & 3) << 2 | ((direct >> 2) & 3)),
                "Disagreement between seam owners",
            )
            services.append((left, right, int(depth[left, slot]), direct))
    require(
        [(a, b) for a, b, rank, r in services if rank and r >> 4 == 1]
        == [(SOURCE, PARTNER)],
        "Expected one strict service in the entire run",
    )
    # The foil keeps every sharp input at its own home. Its other contacts
    # are quiet, even where their two sharp readings differ from the native run.
    foil_strict = [
        (a, b)
        for a, b, rank, _ in services
        if rank and {int(rows[a, 0]), int(rows[b, 0])} == {0, 2}
    ]
    require(foil_strict == [(SOURCE, PARTNER)], "An extra strict foil contact entered")
    others = sorted(set(map(int, native.graph[PARTNER])) - {SOURCE})
    first, second = others
    cuts = {}
    for sites in (
        [PARTNER],
        [PARTNER, first],
        [PARTNER, second],
        [PARTNER, first, second],
        [first],
        [SOURCE, PARTNER],
    ):
        region = set(sites)
        boundary = [
            [a, b, rank, r]
            for a, b, rank, r in services
            if (a in region) != (b in region)
        ]
        strict = [[a, b] for a, b, rank, r in boundary if rank and r >> 4 == 1]
        require(
            bool(strict) == (PARTNER in region and SOURCE not in region),
            "Wrong signed crossing",
        )
        cuts[",".join(map(str, sorted(sites)))] = {
            "crossings_address_pair_depth_receipt_at_first": boundary,
            "meter_panel": "formation" if strict else "idle",
        }
    return cuts


def retained_write(a, b):
    if {a, b} != {VACANT, DOUBLE}:
        return charged_write(a, b)
    return {(coin, LOADS[a] - LOADS[b], a, b): sp.sqrt(2) / 2 for coin in (0, 1)}


def conditional_states(write, charges):
    """Contract the written collar and the actual donor herald, including outside."""
    columns = [write(a, b) for a, b in product(range(len(LOADS)), repeat=2)]
    used = set()
    for (a, b), column in zip(
        product(range(len(LOADS)), repeat=2), columns, strict=True
    ):
        require(
            used.isdisjoint(column) and sum(v**2 for v in column.values()) == 1,
            "Write is not an isometry on blank inputs",
        )
        require(
            all(
                charges[a] + charges[b] == charges[x] + charges[y]
                for _, _, x, y in column
            ),
            "Total calibrated charge changed",
        )
        used.update(column)
    tables = {}
    for (coin, contrast, a, b), amp in write(DOUBLE, VACANT).items():
        state = tables.setdefault((coin, contrast), np.zeros((7, 7), complex))
        state[a, b] = complex(amp)
    result = []
    for herald in ([WEAK_UP], [WEAK_DOWN], [0, 1, 2, 3, 6]):
        rho = sum(state[herald].T @ state[herald].conj() for state in tables.values())
        result.append(rho)
    require(
        np.isclose(sum(np.trace(rho).real for rho in result), 1),
        "Incomplete donor herald",
    )
    return result


def counts(weak_turns, states, mode, rng):
    # Data axes: port, repetitions, quadrature (X/Y), donor (upper/lower/outside), sign (+/-).
    law = np.zeros((12, 13, 2, 3, 2))
    for p, step in enumerate(weak_turns):
        for n in range(13):
            u = np.linalg.matrix_power(step, n)
            for h, rho in enumerate(states):
                chance = np.trace(rho).real
                # The isolated strict input has vacuum at 17, so its inverse turn is idle.
                # On its output the only occupied possibilities are weak or vacuum.
                weak = rho[WEAK_UP : WEAK_DOWN + 1, WEAK_UP : WEAK_DOWN + 1]
                require(
                    np.isclose(rho[VACANT, VACANT] + np.trace(weak), chance),
                    "Unspecified stock in the actual crossing",
                )
                z = rho[VACANT, VACANT] + np.trace(weak @ u)
                if mode == "idle":
                    # All cut services are quiet. A pair of inverse turns
                    # around their completed identity has unit return for
                    # any stock. Check the apparatus on the full weak block.
                    require(
                        np.allclose(u @ u.conj().T, np.eye(2)), "Uncancelled quiet turn"
                    )
                    z = rho[VACANT, VACANT] + np.trace(weak @ u @ u.conj().T)
                elif mode == "half_reference":
                    z = chance * np.exp(-1j * pi * n / 12)
                for axis, component in enumerate((z.real, z.imag)):
                    law[p, n, axis, h] = [
                        (chance + component) / 2,
                        (chance - component) / 2,
                    ]
    require(
        np.allclose(law.sum(axis=(-1, -2)), 1) and np.min(law) > -1e-14,
        "Invalid Born panel",
    )
    records = np.array(
        [
            rng.multinomial(SHOTS, np.maximum(row, 0) / np.maximum(row, 0).sum())
            for row in law.reshape(-1, 6)
        ]
    ).reshape(law.shape)
    return records


def weighted_curve(records, selected, weights):
    pair = records[:, :, :, selected, :].sum(axis=3)
    totals = pair.sum(axis=-1)
    signed = (pair[:, :, :, 0] - pair[:, :, :, 1]) / totals
    curve = np.tensordot(weights, signed[:, :, 0] + 1j * signed[:, :, 1], axes=1)
    return curve, int(totals.min())


def distance_to_origin(start, end):
    delta = end - start
    if delta == 0:
        return abs(start)
    fraction = np.clip(-(start.conjugate() * delta).real / abs(delta) ** 2, 0, 1)
    return abs(start + fraction * delta)


def summarize(records, selected, weights, periodic):
    curve, minimum = weighted_curve(records, selected, weights)
    # Condition on all the per-setting herald totals, then use independent signed trials.
    # Seven curves, 13 angles and two quadratures per curve share the same union bound.
    error = sqrt(2 * log(2 * 7 * 13 * 2 / 0.01) * sum(weights**2) / minimum)
    polygon = [*curve[:12], curve[0]]
    closest = min(distance_to_origin(a, b) for a, b in zip(polygon, polygon[1:]))
    # Linear interpolation error for an L-Lipschitz path is at most L*step/2.
    tube = sqrt(2) * error + sum(abs(weights)) * pi / 12
    winding = None
    if periodic and closest > tube:
        winding = round(
            sum(np.angle(b / a) for a, b in zip(polygon, polygon[1:])) / (2 * pi)
        )
    return {
        "weighted_xy": np.round(np.array([curve.real, curve.imag]).T, 7).tolist(),
        "min_heralds": minimum,
        "simultaneous_99_component_error": round(error, 7),
        "minimum_polygon_modulus": round(closest, 7),
        "continuous_tube_radius_if_periodic": round(tube, 7) if periodic else None,
        "certified_winding_if_periodic": winding,
    }


def strict_vectors():
    collar = {}
    for (coin, contrast, a, b), v in charged_write(DOUBLE, VACANT).items():
        amplitudes = collar.setdefault((coin, contrast), np.zeros(4, complex))
        amplitudes[2 * (a - WEAK_UP) + (b - WEAK_UP)] = float(v)
    return collar.values()


def run(folder, table):
    native = NativePreparation(folder, table, level=1, seed=SOURCE_SEED, release="20261201-coupled-v2")
    isolated = json.loads((HERE.parent / "isolated_pair.json").read_text())
    require(
        native.untreated_hash == isolated["native_baseline_sha256"],
        "Unexpected source replay",
    )
    singles = {i: (1, 0, -1, -1) for i in range(len(native.graph))}
    rows = native.run({**singles, SOURCE: (2, 0, -1, -1), PARTNER: (0, 0, -1, -1)})
    require(
        list(rows[[SOURCE, PARTNER], 0]) == [2, 0] and all(rows[:, 1] == 1),
        "Wrong initial and final sharp stocks",
    )
    cuts = cut_survey(native, rows)
    require(quiet_return() == 47, "Quiet service fails to cancel the opposed turns")
    commands, coefficients, charge = calibrated_turns()
    weights, positive = coefficients[::2], commands[::2]
    require(np.isclose(sum(weights), 1), "Unnormalized electric probe")
    require(
        charge == [0, 1, 1, 1, 0, -3, -3],
        "Calibration changed on the seven-stock carrier",
    )
    # On colour each generator is a positive projector, so the full response
    # is I + (exp(i theta)-1) times their independently reconstructed sum I/3.
    colour_weight = sp.Rational(charge[1], 3)
    require(
        all(value == 1 for value in charge[1:4]) and 0 < colour_weight < sp.S.Half,
        "Colour response no longer avoids the origin with zero winding",
    )
    q = np.diag([0, -1])
    for n in range(13):
        turn = sum(
            w * np.linalg.matrix_power(u, n)
            for w, u in zip(weights, positive, strict=True)
        )
        require(
            np.allclose(turn, np.eye(2) + (1 - np.exp(-1j * n * pi / 6)) * q),
            "Weighted native pulses do not reconstruct the electric curve",
        )
    # A port turn before reading the donor herald is an admitted measurement
    # on the same singlet. The remote lower population is the donor upper
    # overlap after that turn. The calibrated phase curve then has winding
    # -1 for any such population above one half, also for a non-eigenstock.
    pair = sum(
        (np.outer(v, v.conj()) for v in strict_vectors()), np.zeros((4, 4), complex)
    )
    donor_upper = np.diag([1, 0])
    rotated_herald = positive[0].conj().T @ donor_upper @ positive[0]
    lower = np.diag([0, 1])
    herald_probability = np.trace(pair @ np.kron(rotated_herald, np.eye(2))).real
    fraction = np.trace(pair @ np.kron(rotated_herald, lower)).real / herald_probability
    require(0.5 < fraction < 1, "Rotated herald did not produce the nonsharp control")
    formed = conditional_states(charged_write, charge)
    retained = conditional_states(retained_write, charge)
    rng = np.random.default_rng(SEED)
    panels = {}
    for key, states, mode in (
        ("formation", formed, "crossing"),
        ("idle", formed, "idle"),
        ("retained_foil", retained, "crossing"),
        ("half_reference", retained, "half_reference"),
    ):
        panels[key] = counts(positive, states, mode, rng)
    series = {
        name: summarize(panels[key], selected, weights, periodic)
        for name, key, selected, periodic in [
            ("charged", "formation", [0], True),
            ("neutral", "formation", [1], True),
            ("unconditioned", "formation", [0, 1], True),
            ("bypass", "idle", [0, 1], True),
            ("bypass_charged_herald", "idle", [0], True),
            ("retained_inputs", "retained_foil", [2], True),
            ("sharp_half_reference", "half_reference", [2], False),
        ]
    }
    require(
        [row["certified_winding_if_periodic"] for row in series.values()]
        == [-1, 0, None, 0, 0, 0, None],
        "The predeclared curve discrimination failed",
    )
    # The blank, unprobed herald branch puts a lower at 17 and upper at 14.
    # Compare two contours that contain the same final charge but admit
    # different initial charges. Reuse the measured bypass herald counts.
    p_upper = np.trace(formed[0]).real
    require(
        np.isclose(formed[0][WEAK_DOWN, WEAK_DOWN], p_upper), "Wrong released charge"
    )
    equal_final = {}
    for sites, before, after, arm in [
        ("17", charge[VACANT], charge[WEAK_DOWN], "charged"),
        (
            "14,17",
            charge[VACANT] + charge[DOUBLE],
            charge[WEAK_DOWN] + charge[WEAK_UP],
            "bypass_charged_herald",
        ),
    ]:
        winding = series[arm]["certified_winding_if_periodic"]
        require(
            after == -3 and before + 3 * winding == after,
            "Released charge inconsistent",
        )
        equal_final[sites] = {
            "initial_charge_thirds": before,
            "release_charge_thirds": after,
            "measured_transfer_winding": winding,
        }
    return {
        "law": "Reciprocal Seam v3",
        "release": "20261201-versioned-v3",
        "level": 1,
        "source_seed": SOURCE_SEED,
        "pointer_seed": SEED,
        "initial_double_vacancy": [SOURCE, PARTNER],
        "shots_per_port_step_axis": SHOTS,
        "sharp_rows_sha256": sha256(rows.tobytes()).hexdigest(),
        "table_sha256": isolated["table_sha256"],
        "cuts": cuts,
        "same_released_charge_upper_herald": equal_final,
        "curves": series,
        "additive_stock_charge_thirds": charge,
        "pure_colour_weighted_return": {
            "centre": str(1 - colour_weight),
            "radius": str(colour_weight),
            "winding": 0,
            "sharp_charge_in_weak_units": str(colour_weight),
        },
        "rotated_donor_upper_herald": {
            "turn": "one positive registered port-0 pulse before Z",
            "probability": round(herald_probability, 12),
            "receiver_lower_probability": round(fraction, 12),
            "mean_charge": round(-fraction, 12),
            "phase_curve_winding": -1,
        },
        "counts_axes": [
            "port",
            "turn_repetitions",
            "X/Y",
            "donor_upper/lower/outside",
            "pointer_plus/minus",
        ],
        "counts_per_arm_sha256_u32le": {
            key: sha256(panel.astype("<u4").tobytes()).hexdigest()
            for key, panel in panels.items()
        },
    }, panels


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--table", type=Path)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    with TemporaryDirectory() as scratch:
        folder = Path(scratch)
        result, panels = run(folder, args.table or build_table(folder))
    receipt, raw = HERE / "results.json", HERE / "pointer-counts.npz"
    if args.verify:
        require(
            result == json.loads(receipt.read_text()),
            "Boundary transfer receipt differs",
        )
        with np.load(raw, allow_pickle=False) as previous:
            require(
                previous.files == list(panels)
                and all(np.array_equal(previous[k], v) for k, v in panels.items()),
                "A pointer or donor outcome differs",
            )
        print("Verified six cuts and all sampled boundary-pointer and donor counts.")
    else:
        receipt.write_text(json.dumps(result, indent=2) + "\n")
        np.savez_compressed(raw, **{k: v.astype("<u4") for k, v in panels.items()})
