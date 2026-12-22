"""Test a prepared twelve-port current with six sharp material stocks and a coherent label."""

import argparse
from itertools import combinations, permutations
import json
from math import log, sqrt
from pathlib import Path

import numpy as np
from scipy.linalg import block_diag
from scipy.optimize import brentq

from model.candidate_laws.mamenas_visser import candidate as law
from model.executable_model import rotations
from ...observer_metrology.mediated_exchange import instrument
from .port_overlap_records import run as original_overlap
from .retained_current import ray_frame, returned_comparison, self_bank_ready_probability
from .current_chart_paths import audit as chart_audit
from .current_stock_preparation import run as stock_preparations

RESULT = Path(__file__).with_name("collective-port-current.json")


def encoded_columns():
    """In each sharp sector three co-rotating triplets carry a vacuum or an active spin."""
    vacuum = np.zeros((3, 3, 3))
    for i, j, k in permutations(range(3)):
        vacuum[i, j, k] = np.linalg.det(np.eye(3)[[i, j, k]]) / sqrt(6)
    vacuum = vacuum.ravel()
    active = np.kron(np.eye(3), (np.eye(3) / sqrt(3)).ravel()[:, None])
    label = np.eye(3)
    left = np.kron(np.kron(active, vacuum[:, None]), label[:, :1])
    right = np.kron(np.kron(vacuum[:, None], active), label[:, 1:2])
    columns = np.column_stack((left, right))
    np.testing.assert_allclose(columns.T @ columns, np.eye(6), atol=1e-14)
    return columns.reshape((3,) * 7 + (6,))


def material_turn(columns, unitary):
    """Apply each native sharp-sector rotation to its own three physical stocks."""
    out = columns
    for i in range(6):
        start = 0 if i < 3 else 3
        turn = unitary[start : start + 3, start : start + 3]
        out = np.moveaxis(np.tensordot(turn, out, axes=(1, i)), 0, i)
    return out


def controlled_phase(columns, grant):
    """The retained comparisons touch physical stock A1 and the label, regardless of branch."""
    front = np.moveaxis(columns, (0, 6), (0, 1))
    moved = (grant @ front.reshape(9, -1)).reshape(front.shape)
    return np.moveaxis(moved, (0, 1), (0, 6))


def address_response():
    """The incident native turns give the odd tangent and commission each comparison axis."""
    odd, rays, projectors, edges = [], [], [], []
    for p in range(12):
        incident = [e for e in law.LABELLING if p in e]
        assert len(incident) == 5
        rotation = -law.THETA * sum(law.cell_seam_terms(e)[0] for e in incident)
        # Infer the fixed axial ray from the five-contact weak rotation.
        _, _, vh = np.linalg.svd(rotation[:3, :3])
        ray = vh[-1].conj().real
        np.testing.assert_allclose(rotation[:3, :3] @ ray, 0, atol=1e-14)
        edges.append(incident)
        odd.append(rotation)
        rays.append(ray)
        projectors.append(np.outer(ray, ray))
    return np.array(odd), np.array(rays), np.array(projectors), edges


def real_rank(matrices):
    flat = np.array(matrices).reshape(len(matrices), -1)
    return int(np.linalg.matrix_rank(np.column_stack((flat.real, flat.imag)), tol=1e-10))


def incident_turn(incident, contrast):
    pulse = np.eye(6)
    for edge in incident:
        pulse = law.seam_unitary(law.cell_seam_terms(edge), contrast) @ pulse
    return pulse


def weak_positive_hand(phase):
    """Exact finite-setting controlled law; the 10M eight-shot bank has a discrete grid."""
    strength = brentq(lambda s: 3 * instrument.gap(s) - phase, 0, sqrt(2), xtol=1e-15)
    turn = instrument.rotation(strength)
    values, vectors = np.linalg.eig(turn)
    axial = vectors[:, np.argmin(abs(values - 1))]
    circular = vectors[:, np.argmax(np.angle(values))]
    turn = np.linalg.matrix_power(turn, 3)
    z = np.vdot(circular, turn @ circular)
    np.testing.assert_allclose(z, np.exp(1j * phase), atol=2e-14)
    return axial, circular, turn, z


def commission_axes(edges, odd, rays):
    """Infer each weak rotation axis using only fresh linear analyzer counts."""
    step, shots = 1 / 64, 2**30
    entries = ((2, 1), (0, 2), (1, 0))
    # Two stations, twelve ports, two exposures, three coordinates and two analyzers.
    probability_radius = sqrt(log(2 * 288 / 0.01) / (2 * shots))
    station_summaries = []
    for seed in (631027, 631031):
        rng = np.random.default_rng(seed)
        estimates, errors, bounds, detector_counts = [], [], [], []
        for incident, generator, ray in zip(edges, odd, rays, strict=True):
            sampled, model = [], []
            port_counts = []
            for strength in (step, 2 * step):
                frame = incident_turn(incident, strength)[:3, :3].real
                plus = np.array([(frame[k, k] + frame[j, k]) ** 2 / 2 for j, k in entries])
                minus = np.array([(frame[k, k] - frame[j, k]) ** 2 / 2 for j, k in entries])
                plus_count = rng.binomial(shots, plus)
                minus_count = rng.binomial(shots, minus)
                port_counts.append({"plus": plus_count.tolist(), "minus": minus_count.tolist()})
                sampled.append((plus_count - minus_count) / (2 * strength * shots))
                model.append((plus - minus) / (2 * strength))
            vector = 2 * sampled[0] - sampled[1]
            estimates.append((vector / np.linalg.norm(vector)).round(8).tolist())
            tangent = np.array([generator[j, k].real for j, k in entries])
            bias = np.linalg.norm(2 * model[0] - model[1] - tangent)
            vector_error = bias + sqrt(3) * (2.5 / step) * probability_radius
            bound = np.degrees(np.arcsin(vector_error / np.linalg.norm(tangent)))
            angle = np.degrees(np.arccos(np.clip(abs(vector @ ray) / np.linalg.norm(vector), 0, 1)))
            assert angle <= bound
            errors.append(angle)
            bounds.append(bound)
            detector_counts.append(port_counts)
        station_summaries.append(
            {
                "seed": seed,
                "estimated_axes": estimates,
                "analyzer_counts_by_port_and_exposure": detector_counts,
                "worst_axis_angle_deg": round(float(max(errors)), 6),
                "simultaneous_99_angle_bound_deg": round(float(max(bounds)), 6),
            }
        )
    return {
        "shots_per_linear_analyzer": shots,
        "weak_contrasts": [step, 2 * step],
        "stations": station_summaries,
    }


def run():
    assert law.PARAMETERS["port_charge"]["value"] == 0
    odd, rays, projectors, edges = address_response()
    currents = odd + np.array([block_diag(1j * p, np.zeros((3, 3))) for p in projectors])
    brackets = [a @ b - b @ a for a, b in combinations(currents, 2)]
    ranks = [
        real_rank(odd),
        real_rank(projectors),
        real_rank(currents),
        real_rank(brackets),
        real_rank([*currents, *brackets]),
    ]
    assert ranks == [6, 6, 12, 11, 12]
    np.testing.assert_allclose(
        currents.sum(axis=0), block_diag(4j * np.eye(3), np.zeros((3, 3))), atol=1e-14
    )
    axes, conjugates = law.port_vectors()
    line_gram = np.abs(rays @ rays.T) ** 2
    np.testing.assert_allclose(line_gram, np.where(line_gram > 0.5, 1.0, 0.2), atol=1e-14)
    assert np.all((line_gram > 0.5).sum(axis=1) == 2)
    for g in rotations():
        perm = list(g)
        frames = [np.linalg.lstsq(v, v[perm], rcond=None)[0].T for v in (axes, conjugates)]
        chart = block_diag(*frames)
        np.testing.assert_allclose(chart @ currents @ chart.T, currents[perm], atol=2e-14, rtol=0)

    columns = encoded_columns()
    code = columns.reshape(-1, 6)
    # The same frozen seam contrast acts on all six stocks. This checks exact
    # finite code preservation for the nine ordinary 10M booking strengths.
    for edge in law.LABELLING:
        for n in range(9):
            turn = law.seam_unitary(law.cell_seam_terms(edge), sqrt(min(2, n / 2)))
            moved = material_turn(columns, turn).reshape(-1, 6)
            np.testing.assert_allclose(moved, code @ turn, atol=2e-14, rtol=0)
    _, hand = instrument.commission(9 / 4, np.pi / 2, np.random.default_rng(180719))
    label = np.eye(3)
    for ray, proj in zip(rays, projectors, strict=True):
        grant, _ = returned_comparison([ray_frame(ray), label], hand)
        moved = controlled_phase(columns, 17 * grant).reshape(-1, 6)
        expected = block_diag(np.eye(3) + (hand[-1] - 1) * proj, np.eye(3))
        np.testing.assert_allclose(moved, code @ expected, atol=2e-13, rtol=0)
    # With the laboratory weak knobs (contrast h and conditional phase h)
    # the product has the registered tangent at each port. Readout of the
    # finite-strength phase was checked on the full material code above.
    h = 1e-6
    weak = weak_positive_hand(h)
    for p, incident in enumerate(edges):
        pulse = incident_turn(incident, h)
        grant, _ = returned_comparison([ray_frame(rays[p]), label], weak)
        moved = controlled_phase(columns, 17 * grant).reshape(-1, 6)
        phase = code.conj().T @ moved
        np.testing.assert_allclose((phase @ pulse - np.eye(6)) / h, currents[p], atol=2e-5, rtol=0)

    return {
        "archived_comparison": original_overlap(),
        "prepared_code": {
            "axial_reference_calibration": commission_axes(edges, odd, rays),
            "ranks_odd_even_total_brackets_total_with_brackets": ranks,
            "generator_pairs_tested": len(brackets),
            "proper_port_covariance_checks": 12 * 60,
            "ordinary_seam_count_settings_checked_on_encoded_columns": len(law.LABELLING) * 9,
            "retained_phase_ports_checked_on_encoded_columns": len(rays),
            "central_generator_first_branch_relative_phase_rate": 4,
            "port_order_readings": order_test(rays, edges),
            "material_chart_returns": chart_audit(),
            "separate_source_stock_heralds": stock_preparations(),
        },
    }


def order_test(rays, edges):
    """Launch on port 0's ray, apply both ports in each order, read the port 1 ray."""
    a, b = rays[:2]
    np.testing.assert_allclose(abs(a @ b) ** 2, 0.2, atol=1e-14)
    source, detector = (np.kron(v, np.eye(3)[0]) for v in (a, b))
    starts = 2**40
    readings = []
    for station in (657911, 657929):
        rng = np.random.default_rng(station)
        for arm in ("phase", "parked", "full_port"):
            full = arm == "full_port"
            strength = sqrt(0.5)
            _, hand = instrument.commission(
                9 / 4, strength if full else np.pi / 2, rng, park=arm == "parked", flip=full
            )
            ka, kb = [returned_comparison([ray_frame(v), np.eye(3)], hand)[0] for v in (a, b)]
            if full:
                # At this active-branch launch the two other stocks form an
                # invariant trace pair. The sharp-sector turn on the active
                # spin therefore has exactly this action in the full code.
                ka = ka @ np.kron(incident_turn(edges[0], strength)[:3, :3], np.eye(3))
                kb = kb @ np.kron(incident_turn(edges[1], strength)[:3, :3], np.eye(3))
            for order, first, second in [([0, 1], ka, kb), ([1, 0], kb, ka)]:
                output = second @ first @ source
                survival = float(np.linalg.norm(output) ** 2)
                prob = float(abs(np.vdot(detector, output)) ** 2 / survival)
                # A separate, fresh tracial self bank is commissioned for each
                # comparison. The joint grant includes four readiness pairs.
                ready = int(rng.binomial(starts, self_bank_ready_probability() ** 4))
                granted = int(rng.binomial(ready, survival))
                yes = int(rng.binomial(granted, prob))
                radius = sqrt(log(2 * 12 / 0.01) / (2 * granted))
                assert abs(yes / granted - prob) < radius
                readings.append(
                    {
                        "station": station,
                        "arm": arm,
                        "order": order,
                        "hand_phase_radians": round(float(np.angle(hand[-1])), 8),
                        "starts": starts,
                        "ready": ready,
                        "both_grants": granted,
                        "yes": yes,
                        "predicted_fraction": round(prob, 7),
                        "observed_fraction": round(yes / granted, 7),
                        "simultaneous_99_half_width": round(radius, 7),
                    }
                )
    return readings


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    results = run()
    if args.write:
        RESULT.write_text(json.dumps(results, indent=2, allow_nan=False) + "\n")
    elif json.loads(RESULT.read_text()) != results:
        raise ValueError("Collective port comparison differs from its deposited result")
    print(json.dumps(results, indent=2))
