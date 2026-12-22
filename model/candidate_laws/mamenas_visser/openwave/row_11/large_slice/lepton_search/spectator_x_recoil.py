"""Read a two-mark recoil aperture with a marked spectator on the enrolled X gateway."""

import json
from pathlib import Path

import numpy as np

from ..mass_calibration_leptons.bridge_work import store_lift
from ..recoil_search.measure import contact
from . import spectator_work_meter as work
from .singleton_x_recoil import stock_vector


RESULT = Path(__file__).with_name("spectator-x-recoil.json")
C = 0
SHOTS = 2**16
ARM_NAMES = ("posted", "posted_parked", "retained", "retained_parked", "retained_phase_plate")


def at_receiver(launch, exchange, capture):
    """Prepare the actual B/C booking, or replay the same posted settings as a control."""
    lab = work.lab
    owners, words, stocks, _ = work.enrolled()
    _, _, frames = lab.first_internal(owners)
    p, q = lab.PORTS
    observed1 = np.frombuffer(bytes.fromhex(capture["sign1"]), "u1").reshape(2, 33)
    assert observed1[0, 31] == observed1[1, 31]
    n = int(observed1[0, 31]).bit_count()
    stocks[0, p] = frames[0, p, :, launch]
    original_prob = (1 - abs(stocks[0, p] @ stocks[1, q])**2) / 2
    if exchange:
        stocks[0, p], stocks[1, q] = stocks[1, q].copy(), stocks[0, p].copy()
    stocks = lab.turn_gateway(stocks, n)
    banks = np.frombuffer(bytes.fromhex(capture["sign2"]), "u1").reshape(2, 33)
    edges = lab.law.LABELLING
    for seam in reversed(range(len(edges))):
        edge = edges[seam]
        if edge == (C, q):
            count = int(banks[1, seam]).bit_count()
            break
        for i, word in enumerate(words):
            turn = lab.sim.rotation(*edge, int(banks[i, seam]).bit_count())
            for port in edge:
                start = 3 * int((word >> port) & 1)
                stocks[i, port] = turn[start:start + 3, start:start + 3].real @ stocks[i, port]
    assert words[0] == 1 << p and (words[1] >> q) & 1 and not (words[1] >> C) & 1
    return [stocks[0, p], stocks[1, q], stocks[1, C]], float(original_prob), (n, count)


def pack(wave):
    """Keep A marked on both branches and match axes as (A, moving mark, clear)."""
    return wave[3:, 3:, :3], np.swapaxes(wave[3:, :3, 3:], 1, 2)


def path_records(wave):
    b, c = pack(wave)
    def size(x):
        return float(np.vdot(x, x).real)
    return np.array([size(b), size(c), size(b - 1j*c) / 2, size(b + 1j*c) / 2])


def branch_state(prepared, matrix, retained, sign, phase):
    if retained:
        state = contact(prepared, (1, 2), sign, matrix)
    else:
        state = np.einsum("uj,vk,ijk->iuv", matrix, matrix, prepared)
    state[:, :, 3:] *= phase
    return state


def assay(stocks, basis, turn, arm):
    """Joint (contact sign, oriented phase, initial/final rung, independent store) law."""
    retained = arm.startswith("retained")
    parked = arm.endswith("parked")
    matrix = np.eye(6) if parked else turn
    phase = 1j if arm == "retained_phase_plate" else 1
    prepared = np.einsum("i,j,k->ijk", stock_vector(stocks[0], True),
                         stock_vector(stocks[1], True), stock_vector(stocks[2], False))
    weights = abs(basis.conj().T @ stocks[1])**2
    tally = np.zeros((2, 2, 3, 3, 5))
    totals = np.zeros((2, 4))
    for branch, sign in enumerate((1, -1) if retained else (1,)):
        state = branch_state(prepared, matrix, retained, sign, phase)
        rotation = np.eye(3) if retained and sign > 0 else matrix[3:, 3:]
        totals[branch] = path_records(state)
        expected_admission = .5 if retained else 1.
        np.testing.assert_allclose(totals[branch, :2].sum(), expected_admission, atol=1e-13)
        np.testing.assert_allclose(totals[branch, 2:].sum(), expected_admission, atol=1e-13)
        # The common transported mark and the spectator factor out of the
        # path interference. Apply the independently read energy-store lift
        # only to the moving mark, identically on the two address branches.
        u = basis.conj().T @ rotation @ basis
        lifted = store_lift(u)
        for initial in range(3):
            joint = abs(lifted[:, 5*initial + 2].reshape(3, 5))**2
            np.testing.assert_allclose(joint.sum(axis=1), abs(u[:, initial])**2, atol=1e-13)
            tally[branch, :, initial] = totals[branch, 2:, None, None] * weights[initial] * joint
            # Independent wave expansion on the actual three-site, two-mark
            # code after selecting the input rung. Trace the spectator and
            # clear stock only after both terminal observables have acted.
            tagged = np.einsum("i,j,k->ijk", stock_vector(stocks[0], True),
                               stock_vector(basis[:, initial], True), stock_vector(stocks[2], False))
            b, c = pack(branch_state(tagged, matrix, retained, sign, phase))
            quadratures = np.stack((b - 1j*c, b + 1j*c)) / np.sqrt(2)
            resolved = np.einsum("lm,qamc->qalc", basis.conj().T, quadratures)
            bare_joint = weights[initial] * np.sum(abs(resolved)**2, axis=(1, 3))
            np.testing.assert_allclose(tally[branch, :, initial].sum(axis=-1), bare_joint, atol=1e-13)
    np.testing.assert_allclose(tally.sum(), 1, atol=2e-13)
    return tally, totals


def report(tally, totals, gap):
    initial, final, store = np.indices((3, 3, 5))
    positive = final > initial
    gain = final - initial
    residual = gain + store - 2
    marg = tally.sum(axis=(0,1))
    assert marg[residual != 0].sum() == 0
    station = []
    rngs = (601831, 601849)
    for seed in rngs:
        obs = np.random.default_rng(seed).multinomial(SHOTS, tally.ravel()).reshape(tally.shape)
        energy = obs.sum(axis=(0,1))
        station.append({
            "oriented_phase_plus_minus": obs.sum(axis=(0,2,3,4)).tolist(),
            "raw_positive_energy_increments": int(energy[positive].sum()),
            "positive_increments_with_store_debit": int(energy[positive & (store < 2)].sum()),
            "nonzero_energy_after_store_work": int(energy[residual != 0].sum()),
        })
    return {
        "B_C_position_weights": totals[:, :2].sum(axis=0).tolist(),
        "phase_plus_minus_by_branch_per_start": totals[:, 2:].tolist(),
        "probability_raw_positive_rung_increment": float(marg[positive].sum()),
        "mean_rung_change_radians": float(gap * (gain * marg).sum()),
        "probability_nonzero_increment_after_store_work": float(marg[residual != 0].sum()),
        "observed_diagnostics_per_station": station,
    }


def run():
    lab = work.lab
    raw = json.loads(lab.RECEIPT.read_bytes())
    basis, gap = work.rung_basis()
    originals = [at_receiver(i, False, raw["capture"]) for i in range(3)]
    stocks, _, counts = originals[0]
    turn = lab.sim.rotation(C, lab.PORTS[1], counts[1])
    native, path = assay(stocks, basis, turn, "posted")
    assert np.isclose(path[:, 0].sum(), 1.) and np.isclose(path[:, 1].sum(), 0.)
    study = {name: report(*assay(stocks, basis, turn, name), gap) for name in ARM_NAMES}
    controls = []
    for exchange in [False, True]:
        tests = [at_receiver(i, exchange, raw["capture"])[0] for i in range(3)]
        peer_rays = np.array([row[1] for row in tests])
        overlaps = abs(peer_rays.conj() @ peer_rays.T)**2
        np.testing.assert_allclose(overlaps, np.eye(3) if exchange else 1, atol=1e-13)
        all_receipts = [assay(row, basis, turn, "posted")[0] for row in tests]
        distances = [.5 * float(abs(law - all_receipts[0]).sum()) for law in all_receipts]
        controls.append({
            "first_gateway": "explicit_A_B_exchange" if exchange else "archived_posted_turn",
            "B_orbital_squared_overlaps_XY_XZ_YZ": overlaps[np.triu_indices(3,1)].tolist(),
            "joint_momentum_rung_store_tv_relative_to_X": distances,
        })
    np.testing.assert_allclose(controls[0]["joint_momentum_rung_store_tv_relative_to_X"], 0, atol=1e-13)
    assert max(controls[1]["joint_momentum_rung_store_tv_relative_to_X"]) > .1
    blank = np.einsum("i,j,k->ijk", stock_vector(stocks[0], True),
                      stock_vector(stocks[1], False), stock_vector(stocks[2], False))
    np.testing.assert_array_equal(path_records(blank), np.zeros(4))
    return {
        "source_archive_excerpt_sha256": raw["result"]["capture_sha256"],
        "A_B_C_row_ports": [[lab.ROWS[0], lab.PORTS[0]], [lab.ROWS[1], lab.PORTS[1]], [lab.ROWS[1], C]],
        "observed_negative_counts_AB_sweep1_BC_sweep2": counts,
        "native_AB_minus_probability_by_launch_X_Y_Z": [a[1] for a in originals],
        "native_rung_gap_rad_per_reference_turn": float(gap),
        "diagnostic_trials_per_station_arm": SHOTS, "arms": study,
        "source_provenance_controls": controls, "B_clear_blank_aperture_acceptance": 0,
        "scope": "The archive supplies addresses, native antecedent, turns and reader bits. The joint arrival-phase, rung and work instrument runs on repeated preparations. The phase quadrature is a calibrated channel coordinate. It does not by itself supply a physical momentum unit.",
    }


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    text = json.dumps(run(), indent=2, allow_nan=False) + "\n"
    if args.write:
        RESULT.write_text(text)
    else:
        print(text, end="")
