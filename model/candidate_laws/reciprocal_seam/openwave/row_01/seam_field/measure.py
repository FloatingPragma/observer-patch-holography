"""Separate source, native memory, dynamical seam-field comparison and observer readout."""

import argparse
from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations
import json
from pathlib import Path

import numpy as np

from model.executable_model.carrier import CELL_SEAMS
from model.experiments.joined_seam.replay import (
    DOUBLE, KAPPA, LOADS, VACANT, WEAK_DOWN, WEAK_UP, charged_write,
)
from ..regional_moments import calibrated_turns


OUT = Path(__file__).with_name("result.json")
H = F(1, 3)
GAIN = 1.
SHOTS = 2**23
SEED = 202612030104
MOVE_AT = 8
TIME = (0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 12)
DONOR, HOME = 0, 1


def carrier():
    edges = tuple(CELL_SEAMS)
    def neighbors(v):
        return {a if b == v else b for a, b in edges if v in (a, b)}
    release = min(neighbors(HOME) - neighbors(DONOR) - {DONOR})
    compensator = min(neighbors(DONOR) - {HOME, release})
    deform = min(neighbors(release) - {DONOR, HOME, release, compensator})
    faces = [v for v in combinations(range(12), 3) if all(e in edges for e in combinations(v, 2))]
    assert len(faces) == 20 and len(edges) == 30
    outward = np.zeros((12, 30), dtype=int)
    face = np.zeros((30, 20), dtype=int)
    for j, (a, b) in enumerate(edges):
        outward[a, j], outward[b, j] = 1, -1
    for j, (a, b, c) in enumerate(faces):
        face[edges.index((a, b)), j] = 1
        face[edges.index((b, c)), j] = 1
        face[edges.index((a, c)), j] = -1
    assert not np.any(outward @ face)
    stem = edges.index((DONOR, HOME))
    # Fix the detector using only the adjacency of the carrier and its apertures.
    neighbors_by_face = abs(face @ face.T) > 0
    seen, frontier = {stem}, {stem}
    exclude = {DONOR, HOME, release, compensator}
    for distance in range(1, len(edges)):
        frontier = set(np.flatnonzero(neighbors_by_face[list(frontier)].any(axis=0))) - seen
        candidates = [i for i in frontier if exclude.isdisjoint(edges[i])]
        if candidates:
            remote = min(candidates)
            break
        seen |= frontier
    else:
        raise ValueError("No held seam outside the operated ports")
    cuts = {
        "inner": [HOME], "outer": [HOME, release], "outer_deformed": [HOME, release, deform],
        "release_only": [release], "full_cell": list(range(12)),
    }
    return edges, faces, outward, face, release, compensator, (remote, distance), cuts


def source(three_q):
    """Contract the actual strict write and independently track its retained collar."""
    assert len(three_q) == len(LOADS)
    q = tuple(F(x, 3) for x in three_q)
    table = defaultdict(dict)
    for (coin, contrast, left, right), amplitude in charged_write(DOUBLE, VACANT).items():
        table[left, right][coin, contrast] = F(str(amplitude))
    assert set(table) == {(WEAK_UP, WEAK_DOWN), (WEAK_DOWN, WEAK_UP)}
    charged = table[WEAK_UP, WEAK_DOWN]
    neutral = table[WEAK_DOWN, WEAK_UP]
    p = sum(x*x for x in charged.values())
    assert p == sum(x*x for x in neutral.values()) == F(1, 2)
    # The entire normalized collar is the same up to a global sign,
    # not just its contrast histogram. Test every density-matrix entry.
    assert charged.keys() == neutral.keys()
    assert all(charged[a]*charged[b] == neutral[a]*neutral[b] for a in charged for b in charged)
    measured_current = {}
    for label, (left, right) in zip(
        ("charge_at_home", "charge_at_donor"), ((WEAK_UP, WEAK_DOWN), (WEAK_DOWN, WEAK_UP)),
        strict=True,
    ):
        assert q[left] + q[right] == q[DOUBLE] + q[VACANT]
        measured_current[label] = q[right] - q[VACANT]
    # Literal native full-dwell material exchange: even contrast phase
    # and swap-odd eigenphase -1. Independently check both loads here.
    assert LOADS[WEAK_UP] == LOADS[WEAK_DOWN] == 1
    assert KAPPA * (LOADS[WEAK_UP] - LOADS[WEAK_DOWN])**2 == 0
    measured_current["exchange_home_to_release"] = q[WEAK_DOWN] - q[WEAK_UP]
    return q, measured_current, {
        "each_native_herald_probability": str(p),
        "retained_native_collar_joint_amplitudes_for_one_herald": {
            f"{coin},{contrast}": str(a) for (coin, contrast), a in charged.items()
        },
        "all_native_collar_density_entries_agree": True,
    }


def matvec(m, x):
    return [sum(int(z)*v for z, v in zip(row, x, strict=True) if z) for row in m]


def run_arm(events, edges, D, C, compensator, curl, q_initial):
    # One common prepared link to the left of the experiment. It is
    # retained between arms and never calculated from the output charge.
    E, b = [F(0)]*len(edges), [F(0)]*C.shape[1]
    E[edges.index((DONOR, compensator))] = F(-1)
    rho = q_initial.copy()
    assert matvec(D, E) == rho
    # Independent dense propagation for the entire field history.
    h = float(H) if curl else 0.
    evolution = np.block([[np.eye(len(edges))-h*h*C@C.T, h*C],
                          [-h*C.T, np.eye(C.shape[1])]])
    v = np.array([float(x) for x in E+b])
    hist = {}
    for tick in range(max(TIME)+1):
        if tick:
            if curl:
                b = [x-H*y for x,y in zip(b, matvec(C.T, E), strict=True)]
                E = [x+H*y for x,y in zip(E, matvec(C, b), strict=True)]
            v = evolution @ v
            if tick in events:
                a, z, j = events[tick]
                idx = edges.index((a, z))
                E[idx] -= j
                v[idx] -= float(j)
                # Local charge ledger serves only as a held oracle.
                rho[a] -= j
                rho[z] += j
        assert abs(sum(rho)) == 0 and matvec(D, E) == rho
        np.testing.assert_allclose(np.array(E+b, dtype=float), v, rtol=0, atol=2e-14)
        if tick in TIME:
            hist[tick] = tuple(E), tuple(rho)
    return hist


def measure(arms, D, cuts, remote, first, edges):
    fields = np.array([[arms[name][t][0] for t in TIME] for name in arms], dtype=float)
    angles = fields*GAIN
    assert np.max(abs(angles)) < np.pi/2
    xy = np.stack((np.cos(angles), np.sin(angles)), axis=-1)
    rng = np.random.default_rng(SEED)
    reference_fields = np.array([-1., 0., 1.])
    calibration_angles = GAIN*reference_fields
    calibration_xy = np.stack((np.cos(calibration_angles), np.sin(calibration_angles)), axis=-1)
    cal_plus = rng.binomial(SHOTS, (1+calibration_xy)/2)
    cal_signs = 2*cal_plus/SHOTS - 1
    cphase = np.arctan2(cal_signs[:, 1], cal_signs[:, 0])
    gain_fit, offset_fit = (cphase[2]-cphase[0])/2, (cphase[2]+cphase[0])/2
    plus = rng.binomial(SHOTS, np.clip((1+xy)/2, 0, 1))
    samples = 2*plus/SHOTS - 1
    # Two bounded signed averages per edge. The angle of a unit circle
    # point subject to an error disk of radius r changes by at most asin(r).
    e = float(np.sqrt(2*np.log(2*(xy.size+calibration_xy.size)/.01)/SHOTS))
    assert np.max(abs(samples-xy)) <= e
    assert np.max(abs(cal_signs-calibration_xy)) <= e
    p_err = np.arcsin(np.sqrt(2)*e)
    assert gain_fit > p_err and abs(cphase[1] - offset_fit) <= 2*p_err
    phase = np.arctan2(samples[..., 1], samples[..., 0])
    estimated = (phase-offset_fit)/gain_fit
    # Propagate separate bounds on the detector, calibration offset, and gain.
    # For a difference of readings the common offset cancels.
    err = float((2*p_err+p_err*np.max(abs(estimated)))/(gain_fit-p_err))
    def contrast_radius(contrast):
        return float((2*p_err+abs(contrast)*p_err)/(gain_fit-p_err))
    boundary = {}
    for name, ports in cuts.items():
        weights = D[ports, :].sum(axis=0)
        result = estimated @ weights
        radius = err*int(np.sum(abs(weights)))
        checks = np.array([[sum(arms[a][t][1][p] for p in ports) for t in TIME] for a in arms], float)
        assert np.max(abs(result-checks)) <= radius + 1e-14
        boundary[name] = {
            "ports": ports,
            "signed_edges": [[*edges[k], int(w)] for k,w in enumerate(weights) if w],
            "expected_charge": checks.tolist(),
            "read_flux": result.tolist(), "simultaneous_absolute_error_bound": radius,
        }
    arms_order = list(arms)
    ia, ib = (arms_order.index(a) for a in ("charged_parked", "neutral_at_home"))
    xa, xb = (arms_order.index(a) for a in ("charged_curl_off", "neutral_curl_off"))
    i = TIME.index(first)
    contrast = float(estimated[ia,i,remote]-estimated[ib,i,remote])
    counter = float(estimated[xa,i,remote]-estimated[xb,i,remote])
    expected = arms["charged_parked"][first][0][remote] - arms["neutral_at_home"][first][0][remote]
    assert all(
        arms["charged_parked"][t][0][remote] == arms["neutral_at_home"][t][0][remote]
        for t in TIME if t < first
    )
    assert abs(contrast) > contrast_radius(contrast) and abs(counter) <= contrast_radius(counter)
    # Both arms have the same means when sampled blindly in either region.
    # For the product compare their paired outcome laws, not a product of means.
    home, release = cuts["inner"][0], cuts["release_only"][0]
    placements = [tuple(arms[a][12][1][k] for k in (home, release))
                  for a in ("charged_parked", "charged_moved")]
    halves = tuple(arms["sharp_half_control"][12][1][k] for k in (home, release))
    assert [sum(p[k] for p in placements)/2 for k in range(2)] == list(halves)
    products = {}
    for name in ("charged_parked", "charged_moved", "sharp_half_control"):
        a = arms_order.index(name)
        x, y = (boundary[k]["read_flux"][a][-1] for k in ("inner","release_only"))
        dx, dy = (boundary[k]["simultaneous_absolute_error_bound"] for k in ("inner","release_only"))
        products[name] = x*y, abs(x)*dy + abs(y)*dx + dx*dy
    mixed, mixed_err = (sum(products[a][k] for a in ("charged_parked","charged_moved"))/2
                        for k in range(2))
    sharp, sharp_err = products["sharp_half_control"]
    assert abs(mixed-sharp) > mixed_err+sharp_err
    return {
        "calibration": {
            "independent_applied_reference_fields": reference_fields.tolist(),
            "reference_x_y_plus_counts": cal_plus.tolist(),
            "fitted_gain_and_offset": [float(gain_fit), float(offset_fit)],
            "simultaneous_gain_and_offset_absolute_bounds": [float(p_err)]*2,
        },
        "draws_per_axis": SHOTS, "seed": SEED,
        "axis_order": ["cosine", "sine"], "arms_order": arms_order, "steps": TIME,
        "x_y_plus_counts": plus.tolist(), "per_edge_99_absolute_error_bound": err,
        "boundary_records": boundary,
        "held_receiver": {
            "seam": edges[remote], "first_step_tested": first,
            "exact_source_contrast": str(expected), "measured_source_contrast": contrast,
            "source_contrast_error_bound": contrast_radius(contrast),
            "measured_curl_off_contrast": counter,
            "curl_off_contrast_error_bound": contrast_radius(counter),
        },
        "two_region_charge_product": {
            "whole_charge_mixture": [mixed, mixed_err], "sharp_half_control": [sharp, sharp_err],
            "exact_products": [str(sum(x*y for x,y in placements)/2), str(halves[0]*halves[1])],
        },
    }


def run():
    edges, faces, D, C, release, compensator, (remote, distance), cuts = carrier()
    _, _, three_q = calibrated_turns()
    q, j, native = source(three_q)
    initial = [F(0)]*12
    initial[DONOR], initial[compensator] = q[DOUBLE], F(1)
    at_home = (DONOR, HOME, j["charge_at_home"])
    at_donor = (DONOR, HOME, j["charge_at_donor"])
    move = (HOME, release, j["exchange_home_to_release"])
    specifications = {
        "charged_parked": (at_home, None, True),
        "neutral_at_home": (at_donor, None, True),
        "charged_moved": (at_home, move, True),
        "charged_curl_off": (at_home, None, False),
        "neutral_curl_off": (at_donor, None, False),
        "sharp_half_control": (at_home, (*move[:2], move[2]/2), True),
    }
    arms = {name: run_arm({1: birth, **({MOVE_AT: later} if later else {})},
                          edges, D, C, compensator, curl, initial)
            for name, (birth, later, curl) in specifications.items()}
    first = distance + 1  # Source kick lands at tick 1, one face hop per tick.
    assert first in TIME
    return {
        "scope": "Declared field extension on one native carrier cell. Not the frozen Reciprocal Seam field law.",
        "ports": 12, "oriented_seams": edges, "oriented_faces": faces,
        "donor_home_release_compensator": [DONOR, HOME, release, compensator],
        "simulation_step": str(H), "release_step": MOVE_AT,
        "source_current_in_e": {k: str(v) for k, v in j.items()},
        "native_comparison": native,
        "observer_records": measure(arms, D, cuts, remote, first, edges),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    data = json.dumps(run(), separators=(",", ":"), allow_nan=False) + "\n"
    if args.verify:
        if data != OUT.read_text():
            raise SystemExit("Stored seam-field receipt differs from the replay")
    else:
        OUT.write_text(data)
    print("Verified native collar, exact field continuity, held seam and two-region controls.")


if __name__ == "__main__":
    main()
