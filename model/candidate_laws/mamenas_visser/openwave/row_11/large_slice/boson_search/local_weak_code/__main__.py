"""Test an apparent local weak spinor against the booked turn and the charge clock."""

import argparse
from hashlib import sha256
import json
from math import log, sqrt
from pathlib import Path

import numpy as np

from ..collective_scalar_clock.__main__ import ensemble, read_clock
from ..scalar_material_probe.__main__ import enrolled_pairs, replay
from ..scalar_neutral_mixing.__main__ import axial_vector, clock_frame
from ..vertex_or_transient.__main__ import verify
from ...lepton_search.electron_spin_charge import charge_readout
from .....row_22.lean_10m_evidence.colour_bracket import port_generators, recorded_owners


HERE = Path(__file__).resolve().parent
TOL = 2e-12
OBSERVERS = ("scalar_clock", "plane_herald", "dark_order", "axial_escape")


def squared_norm(columns):
    return np.sum(abs(columns)**2, axis=-1)


def half_turn(axis):
    return 2*np.outer(axis, axis) - np.eye(3)


def prepare_probe(coupled, archived_axes):
    def read(native, _, stocks, turn, _calibration):
        angle, generators = clock_frame(turn, archived_axes)
        a, b = [axial_vector((-1j * generators[k]).real) for k in (2, 0)]
        normal = np.cross(a, b)
        frame = np.stack((a, b, normal), axis=1)
        np.testing.assert_allclose(frame.T @ frame, np.eye(3), atol=TOL, rtol=0)
        plane = frame[:, :2] @ frame[:, :2].T
        outside = np.outer(normal, normal)
        a_turn, b_turn = half_turn(a), half_turn((a+b) / sqrt(2))
        difference = (a_turn @ b_turn - b_turn @ a_turn) / 2
        np.testing.assert_allclose(difference.T @ difference, plane, atol=TOL, rtol=0)
        np.testing.assert_allclose((a_turn @ b_turn + b_turn @ a_turn) @ plane, 0,
                                   atol=TOL, rtol=0)
        eigen_spill = squared_norm((outside @ turn @ frame[:, :2]).T)
        np.testing.assert_allclose(eigen_spill, [0., np.sin(angle)**2], atol=TOL, rtol=0)

        left, right = np.moveaxis(stocks, -2, 0)
        pairs = np.einsum("...i,...j->...ij", left, right).reshape(*native.shape, 9)
        clock = read_clock(coupled, pairs)
        np.testing.assert_allclose(2*clock-1, (1-2*native)/3, atol=TOL, rtol=0)
        # The partner is a spectator in this changed order apparatus.
        herald = squared_norm(right @ plane.T)
        dark = squared_norm(right @ (difference @ plane).T)
        spilled = squared_norm(right @ (outside @ turn @ plane).T)
        np.testing.assert_allclose(dark, herald, atol=TOL, rtol=0)
        np.testing.assert_allclose(spilled, np.sin(angle)**2 * abs(right @ b)**2,
                                   atol=TOL, rtol=0)

        references = [charge_readout(v) for v in (a, b)]
        assert [r["source_minus_clear_reference_coulomb_units"] for r in references] == [1., 1.]
        # Both logical tags use the marked block. A separately prepared
        # opposite-sector reference sets the sign on the charge detector.
        charge = np.diag([0.] * 3 + [1.] * 3)
        logical = np.vstack((np.zeros((3, 2)), frame[:, :2]))
        opposite = np.column_stack((np.r_[a, np.zeros(3)], np.r_[np.zeros(3), b]))
        before = np.array([np.diag(code.T @ charge @ code) for code in (logical, opposite)])
        displacement = before[:, ::-1] - before
        np.testing.assert_allclose(displacement, [[0, 0], [1, -1]], atol=TOL, rtol=0)
        # Borrow a single dark-clock calibration shared by both logical
        # eigenlines and independently verify its unchanged gain.
        cal0, cal1 = references
        assert cal0["clock_gain"] == cal1["clock_gain"]
        return np.stack((clock, herald, dark, spilled), axis=-1), {
            "booked_fractional_angle_rad": round(angle, 12),
            "basis_escape_probabilities": np.round(eigen_spill, 12).tolist(),
            "charge_standard": cal0,
            "charge_loads_local_code_and_opposite_sector_control": before.round(12).tolist(),
            "signed_reverse_steps_for_code_and_control": displacement.round(12).tolist(),
        }
    return read


def count_panels(result_rows, design):
    n = design["starts_per_panel"]
    seeds = design["readout_seeds"]
    family = sum(p.size + 16 for _, p in result_rows) * len(seeds)
    radius = sqrt(log(2*family/.01) / (2*n))
    labs = [np.random.default_rng(seed) for seed in seeds]
    reports = []
    for metadata, p in result_rows:
        measurements = metadata.pop("co_rotated_preparation")
        metadata.pop("material_clock_minus_reference_axial_and_transverse")
        p = p.round(12).clip(0, 1)
        draws = np.stack([lab.binomial(n, p) for lab in labs])
        assert np.max(abs(draws/n-p)) <= radius
        contrast = (draws[:, :, 0, 0] - draws[:, :, 1, 0]) / n
        resolved = np.all(contrast > 2*radius, axis=0) | np.all(contrast < -2*radius, axis=0)
        leaked = np.all(draws[..., 3]/n > radius, axis=0)
        dark = np.all(draws[..., 2]/n > radius, axis=0)
        assert np.any(leaked) and np.any(resolved)
        conditional = np.divide(p[..., 3], p[..., 1], out=np.zeros(p.shape[:2]),
                                where=p[..., 1] > TOL)

        cal = measurements["charge_standard"]
        marked = cal["dark_probabilities_original_mark"]
        clear = cal["dark_probabilities_fresh_clear_reference"]
        # Two sector-sensitive offers on separate copies of each complete
        # charge calibration, ordered local a/b and opposite-sector a/b.
        charge_prob = np.asarray([[marked, marked], [clear, marked]])
        charge_counts = np.stack([lab.binomial(n, charge_prob) for lab in labs])
        assert np.max(abs(charge_counts/n-charge_prob)) <= radius
        signed = 3 * np.diff((charge_counts[..., 0]-charge_counts[..., 1])/n, axis=-1)
        signed = signed[..., 0] / cal["clock_gain"]
        charge_bound = 12*radius/cal["clock_gain"]
        np.testing.assert_array_less(abs(signed[:, 0]), charge_bound)
        np.testing.assert_array_less(abs(signed[:, 1]-1), charge_bound)
        assert charge_bound < .5
        reports.append({**metadata, **measurements, "prepared_arms": p.shape[0]*p.shape[1],
                        "scalar_contrasts_resolved_at_both_labs": int(resolved.sum()),
                        "dark_returns_resolved_at_both_labs": int(dark.sum()),
                        "out_of_plane_returns_resolved_at_both_labs": int(leaked.sum()),
                        "max_conditional_out_of_plane_probability": round(float(conditional.max()), 12),
                        "charge_counts_by_lab_code_slot_reference": charge_counts.tolist(),
                        "positive_charge_step_by_lab_code": signed.round(12).tolist(),
                        "simultaneous_charge_step_margin": round(charge_bound, 12),
                        "observer_counts_sha256": sha256(draws.astype(">i8").tobytes()).hexdigest()})
    return {"bank_size": n, "bank_seeds": seeds, "probability_margin_99": radius,
            "meter_order": list(OBSERVERS), "gateways": reports}


def run(design, raw):
    appointments = (HERE / design["matched_appointments"]).read_bytes()
    trace = (HERE / design["trace_clock"]).read_bytes()
    coupled, *_ = ensemble(json.loads(trace))
    _, turns = port_generators(recorded_owners()[0])
    read = prepare_probe(coupled, [axial_vector(turn) for turn in turns])
    results = [replay(pair, json.loads(appointments), read=read) for pair in enrolled_pairs()]
    return {"design_sha256": sha256(raw).hexdigest(),
            "appointment_design_sha256": sha256(appointments).hexdigest(),
            "trace_clock_design_sha256": sha256(trace).hexdigest(),
            **count_panels(results, design)}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    raw = (HERE/"design.json").read_bytes()
    receipt = HERE/"receipt.json"
    result = run(json.loads(raw), raw)
    report = json.dumps(result, indent=2, allow_nan=False) + "\n"
    if args.write:
        receipt.write_text(report)
    else:
        verify(json.loads(receipt.read_bytes()), json.loads(report))
    for row in result["gateways"]:
        print(row["source_and_receiver"], row["prepared_arms"],
              row["dark_returns_resolved_at_both_labs"],
              row["out_of_plane_returns_resolved_at_both_labs"],
              row["positive_charge_step_by_lab_code"])
