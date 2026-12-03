"""Clocked collective response of three actual Level 202 faces to one heralded birth."""

import argparse
from fractions import Fraction
import json
from math import acos
from pathlib import Path

import sympy as sp
import numpy as np

from ...electric import CHARGE_THIRDS, ElectricField, repair_terms, swap_term
from ...clocks.audit import GAP, UNIT, pulse_probabilities

HERE = Path(__file__).resolve().parent
H = sp.Rational(1, 3)
READS = 18
PROBE = (1557806886, 1557806887)


def geometry(wiring):
    edges = [(e["a"], e["b"]) for e in wiring["edges"]]
    faces = wiring["faces"]
    sites = sorted({p for edge in edges for p in edge})
    divergence = sp.zeros(len(sites), len(edges))
    boundary = sp.zeros(len(edges), len(faces))
    for j, (a, b) in enumerate(edges):
        divergence[sites.index(a), j] = 1
        divergence[sites.index(b), j] = -1
    for j, face in enumerate(faces):
        for a, b in zip(face, face[1:] + face[:1], strict=True):
            boundary[edges.index(tuple(sorted((a, b)))), j] = 1 if a < b else -1
    assert divergence * boundary == sp.zeros(len(sites), len(faces))
    assert boundary.T * boundary == sp.Matrix([[6, -1, 0], [-1, 6, -1], [0, -1, 6]])
    assert len(edges) - len(sites) + 1 == boundary.rank() == 3
    return edges, faces, sites, divergence, boundary


def readings(edges, faces, boundary, start):
    field = ElectricField(
        edges,
        {e: Fraction(value) for e, value in zip(edges, start, strict=True)},
        faces=faces,
    )
    left_inverse = (boundary.T * boundary).inv() * boundary.T
    electric = start
    magnetic = sp.zeros(len(faces), 1)
    history = [(electric, magnetic)]
    for _ in range(READS):
        field.step(Fraction(H))
        next_e = sp.Matrix([field.read(*edge) for edge in edges])
        # Reconstruct the magnetic read with the independently recorded change
        # of electric flux. Check every seam, including the two shared seams.
        next_b = left_inverse * (next_e - electric) / H
        assert next_e - electric == H * boundary * next_b
        assert next_b - magnetic == -H * boundary.T * electric
        assert list(next_b) == [field._magnetic[tuple(face)] for face in faces]
        electric, magnetic = next_e, next_b
        history.append((electric, magnetic))
    return history


def characterize(hist):
    # The far magnetometer is a receiver at one site. Infer a temporal
    # annihilating polynomial there, then recover spatial profiles at held lags.
    mag = [r[1] for r in hist]

    def symmetric_read(lag, degree):
        return sum(
            (
                sp.binomial(degree, j) * mag[lag + degree - 2 * j]
                for j in range(degree + 1)
            ),
            sp.zeros(3, 1),
        )

    training = [3, 4, 5]
    mat = sp.Matrix([[symmetric_read(t, p)[2] for p in range(3)] for t in training])
    target = sp.Matrix([-symmetric_read(t, 3)[2] for t in training])
    coeff = list(mat.inv() * target) + [sp.Integer(1)]
    variable = sp.Symbol("x")
    polynomial = sp.Poly(sum(c * variable**i for i, c in enumerate(coeff)), variable)
    for t in range(8, READS - 2):
        assert sum(
            (coeff[p] * symmetric_read(t, p) for p in range(4)), sp.zeros(3, 1)
        ) == sp.zeros(3, 1)
    roots = sorted(sp.solve(polynomial.as_expr(), variable), key=float, reverse=True)
    assert len(roots) == 3
    outputs = []
    for root in roots:
        projector = sp.Poly(sp.prod(variable - u for u in roots if u != root), variable)
        lag = 11
        profile = sp.simplify(
            sum(
                (projector.nth(p) * symmetric_read(lag, p) for p in range(3)),
                sp.zeros(3, 1),
            )
        )
        assert profile[0] != 0
        ratio = sp.simplify(profile[1] / profile[0])
        assert sp.simplify(
            sp.Matrix([profile[1], profile[0] + profile[2], profile[1]])
            - ratio * profile
        ) == sp.zeros(3, 1)
        # Use the finite modal relation after independently fitting both rates.
        assert sp.simplify(root - (2 - H**2 * (6 - ratio))) == 0
        outputs.append(
            {
                "temporal_two_cosine": str(root),
                "spatial_two_cosine": str(ratio),
                "temporal_angle_per_curl_step": acos(float(root / 2)),
                "spatial_angle_per_surveyed_face": acos(float(ratio / 2)),
                "held_relative_profile": [
                    str(sp.simplify(value / profile[0])) for value in profile
                ],
            }
        )
    return {
        "training_lags": training,
        "holdout_lags": list(range(8, READS - 2)),
        "held_spatial_lag": 11,
        "temporal_polynomial_coefficients": [str(c) for c in coeff],
        "modes": outputs,
    }


def clock_reference():
    # The field-step calendar does not contain a material timestamp. To test
    # whether furnishing one could distinguish the preparations, independently
    # pulse the established remote port-zero hand once per declared step.
    # Every field/source arm is compared to the same booked hand standard.
    rng = np.random.default_rng(202612033049)
    shots = 2**22
    readings = []
    for setting in ("booked", "parked"):
        for lag in range(5):
            exposure = lag if setting == "booked" else 0
            prob = pulse_probabilities(exposure, GAP)
            clicks = rng.binomial(shots, prob)
            centered = clicks / shots - 1 / 6
            phase = float(np.angle(centered[0] + 1j * centered[1]))
            readings.append(
                {
                    "setting": setting,
                    "field_lag": lag,
                    "hand_exposures": exposure,
                    "positive_port_zero_counts": list(map(int, clicks)),
                    "principal_hand_phase": phase,
                }
            )
    x = np.arange(5, dtype=float)
    slope, intercept = np.polyfit(
        x, [r["principal_hand_phase"] for r in readings[:5]], 1
    )
    # Joint Hoeffding bound on all 20 binary means. Conversion to phase uses
    # the known hand radius, including the possible error on both quadratures.
    delta = np.sqrt(np.log(2 * 20 / 0.01) / (2 * shots))
    swing = 0.25 / np.sqrt(3)
    angle_error = np.arcsin(np.sqrt(2) * delta / swing)
    slope_error = angle_error * sum(abs(x - 2)) / sum((x - 2) ** 2)
    assert abs(slope - GAP * UNIT) < slope_error
    assert all(abs(r["principal_hand_phase"]) < angle_error for r in readings[5:])
    return {
        "physical_appointment": "A separate port-zero clock exposure pi/6 is booked once per curl update.",
        "shots_per_quadrature": shots,
        "pointer_records": readings,
        "fitted_hand_radians_per_field_step": float(slope),
        "fitted_intercept": float(intercept),
        "joint_99_slope_halfwidth": float(slope_error),
        "reference_rate": GAP * UNIT,
    }


def run():
    wire = json.loads((HERE / "collective-wiring.json").read_text())
    edges, faces, sites, D, C = geometry(wire)
    source = wire["source"]
    edge = (source["a"], source["b"])
    assert (source["receipts"][0] & 3, source["receipts"][1] & 3) == (0, 2)
    native = repair_terms(0, 6)
    matched = [s for s in native if s.flux == source["outward"]]
    assert all((s.left, s.right) == (5, 4) for s in matched)
    assert sum(abs(s.amplitude) ** 2 for s in matched) == sp.Rational(1, 2)
    quiet_birth = [s for s in native if s.flux == 0]
    assert all((s.left, s.right) == (4, 5) for s in quiet_birth)
    initial = {p: 0 for p in sites}
    initial[edge[1]] = 6
    for p in (PROBE[0], 1557806171, 1557806904):
        initial[p] = 1

    def charge(stocks):
        return sp.Matrix([CHARGE_THIRDS[stocks[p]] for p in sites])

    def gradient_for(rho):
        # Fix one redundant vertex potential. The edge gradient is unique.
        reduced = D[:-1, :]
        grad = reduced.T * (reduced * reduced.T).inv() * rho[:-1, :]
        assert D * grad == rho and C.T * grad == sp.zeros(3, 1)
        return grad

    before = gradient_for(charge(initial))
    impulse = sp.zeros(len(edges), 1)
    impulse[edges.index(edge)] = matched[0].flux
    post = initial.copy()
    post[edge[0]], post[edge[1]] = 5, 4
    vacancy = post.copy()
    vacancy[edge[1]] = 0
    for stock in (post, vacancy):
        assert D * (before + impulse) == charge(stock)
        for p, q in edges:
            col = repair_terms(stock[p], stock[q])
            assert len(col) == 1 and (
                col[0].left,
                col[0].right,
                col[0].flux,
                col[0].amplitude,
            ) == (stock[p], stock[q], 0, 1)
    assert repair_terms(post[edge[1]], 6)[0].collar is None
    assert all(s.collar is not None for s in repair_terms(vacancy[edge[1]], 6))
    transverse = C * (C.T * C).inv() * C.T * impulse
    assert D * transverse == sp.zeros(len(sites), 1)
    assert C.T * (impulse - transverse) == sp.zeros(3, 1)
    assert before + impulse - transverse == gradient_for(charge(post))
    born = readings(edges, faces, C, before + impulse)
    erased = readings(edges, faces, C, gradient_for(charge(vacancy)) + transverse)
    empty = readings(edges, faces, C, transverse)
    withholding = readings(edges, faces, C, before)
    assert born == erased
    assert all(b == sp.zeros(3, 1) and e == before for e, b in withholding)
    for (matter_e, matter_b), (empty_e, empty_b) in zip(born, empty, strict=True):
        assert (
            matter_e - (before + impulse) == empty_e - transverse
            and matter_b == empty_b
        )
    # A charged terminal probe books a full colour/vacancy exchange at a
    # distinct far edge. Work is measured by the change in the invariant
    # staggered field energy; each lag is a fresh detector copy.
    current = sp.zeros(len(edges), 1)
    term = swap_term(post[PROBE[0]], post[PROBE[1]])
    assert term.flux == -1
    current[edges.index(PROBE)] = term.flux

    def energy(e, b):
        return ((e.T * e)[0] + (b.T * (b - H * C.T * e))[0]) / 18

    def work(e, b):
        return energy(e + current, b) - energy(e, b)

    def temporal_work(history):
        zero = work(*history[0])
        return [work(e, b) - zero for e, b in history]

    work_hist = temporal_work(born)
    assert work_hist == temporal_work(erased) == temporal_work(empty)
    assert all(energy(e, b) == energy(*born[0]) for e, b in born)
    assert all(energy(e, b) == energy(*empty[0]) for e, b in empty)
    assert not any(temporal_work(withholding))
    assert any(w != 0 for w in work_hist)
    character = characterize(born)
    assert character == characterize(empty) == characterize(erased)
    clock = clock_reference()
    for mode in character["modes"]:
        mode["mode_turns_per_booked_hand_turn"] = (
            mode["temporal_angle_per_curl_step"]
            / clock["fitted_hand_radians_per_field_step"]
        )
    return {
        "run": wire["run"],
        "source": edge,
        "herald_weight": "1/2",
        "occupied_neutral": edge[1],
        "source_present_or_removed_double_probe_strict_probabilities": [0, 1],
        "field_step": "1/3",
        "receiving_colour_exchange": PROBE,
        "receiving_current_e": "-1/3",
        "calibrated_charge_reference_sites": [PROBE[0], 1557806171, 1557806904],
        "number_of_joint_read_lags": len(born),
        "number_of_electric_seams": len(edges),
        "field_only_divergence_at_all_sites": 0,
        "independent_modal_read": character,
        "clock_control": clock,
        "far_field_records": [
            {
                "lag": t,
                "three_face_magnetic_readings_thirds": list(map(str, b)),
                "far_probe_work_relative_to_zero_lag_in_e_squared_units": str(
                    work_hist[t]
                ),
            }
            for t, (_, b) in enumerate(born)
        ],
        "empty_divergence_free_initial_flux_thirds": [str(x) for x in transverse],
        "charged_postbirth_static_flux_thirds": [
            str(x) for x in gradient_for(charge(post))
        ],
        "all_neutral_removed_absolute_field_and_remote_probe_reads_equal": bool(
            born == erased
        ),
        "all_empty_transverse_and_birth_time_variations_equal": True,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    data = json.dumps(run(), indent=2, allow_nan=False) + "\n"
    if args.verify:
        assert data == (HERE / "collective-response.json").read_text()
        print(
            "Verified the three independently read field modes, the physical transverse control and the remote charged probe."
        )
    else:
        print(data, end="")
