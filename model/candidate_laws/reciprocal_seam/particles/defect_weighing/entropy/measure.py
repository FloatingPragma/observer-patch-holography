"""Recover the contact-energy law from a named charge's booked return counts."""

import argparse
from collections import Counter
from hashlib import sha256
from itertools import combinations
import json
from math import cos, exp, log, pi, sin, sqrt
from pathlib import Path
import sys

import numpy as np
import sympy as sp

HERE = Path(__file__).resolve().parent
RER = next(p for p in HERE.parents if (p / "model/executable_model").is_dir())
sys.path.insert(0, str(RER))
from model.candidate_laws.reciprocal_seam.openwave.row_02.energy_exchange.vacancy_spectrum import (
    preparations,
)
from model.executable_model.carrier import CELL_SEAMS
from model.experiments.joined_seam.replay import KAPPA

ARCHIVE = Path(
    "/Volumes/My Passport/OPH Universes/Reciprocal Seam/20261203-electric-seams-v1/observations"
)
SOURCE = (
    RER
    / "model/candidate_laws/reciprocal_seam/openwave/row_02/energy_exchange/chamber-loading.json"
)
x = sp.Symbol("x")


def count_return_words(seams, port):
    """Every admitted local hop word contributes once to its final mouth."""
    neighbours = {a: [] for a in range(12)}
    for a, b in seams:
        neighbours[a].append(b)
        neighbours[b].append(a)
    (degree,) = {len(v) for v in neighbours.values()}
    endpoints = Counter([port])
    returns = [1]
    for _ in range(8):
        arrived = Counter()
        for mouth, n in endpoints.items():
            for other in neighbours[mouth]:
                arrived[other] += n
        endpoints = arrived
        assert sum(arrived.values()) == degree ** len(returns)
        returns.append(arrived[port])
    return degree, returns


def recover(seams, port):
    degree, moments = count_return_words(seams, port)
    # The first singular moment matrix supplies an annihilator. Its last coefficient
    # is normalized to one, fixing its roots without regulator or fitted masses.
    for size in range(1, 5):
        gram = sp.Matrix(size + 1, size + 1, lambda i, j: moments[i + j])
        null = gram.nullspace()
        if null:
            break
    assert len(null) == 1 and null[0][-1] != 0
    polynomial = sum((b / null[0][-1]) * x**j for j, b in enumerate(null[0]))
    roots = list(sp.polys.polytools.real_roots(polynomial))
    assert len(roots) == size == len(set(roots))
    weights = sp.Matrix(size, size, lambda j, k: roots[k] ** j).inv() * sp.Matrix(
        moments[:size]
    )
    rows = sorted(
        [
            (
                sp.simplify(
                    (sp.Rational(str(KAPPA)) + sp.Rational(1, 2)) * degree - r / 2
                ),
                sp.simplify(w),
            )
            for r, w in zip(roots, weights, strict=True)
        ],
        key=lambda pair: float(pair[0]),
    )
    assert all(w > 0 for _, w in rows)
    for n in range(len(moments)):
        assert (
            sp.simplify(
                sum(w * r**n for r, w in zip(roots, weights, strict=True)) - moments[n]
            )
            == 0
        )
    return degree, moments, sp.factor(polynomial), rows


def evaluate(lines, beta):
    return sum(float(w) * exp(-beta * float(E)) for E, w in lines)


def compare(lines, bank, n):
    energy = np.array([float(e) for e, w in lines])
    weights = np.array([float(w) for e, w in lines])
    counts = np.array(bank["line_counts"])
    assert counts.sum() == n
    assert np.allclose(energy, bank["line_energies"], rtol=0, atol=1e-8)
    residual = float(max(abs(counts / n - weights)))
    limit = sqrt(log(2 * 14 / 0.01) / (2 * n))
    assert residual < limit
    return {
        "point_return_lines": [[str(e), str(w)] for e, w in lines],
        "archived_line_counts": counts.tolist(),
        "max_probability_error": residual,
        "simultaneous_99_half_width_14_bins": limit,
        "held_mean": float(energy @ (counts / n)),
    }


def orbital_clock(single):
    source = SOURCE.parent / "tag-phase.json"
    clock = json.loads(source.read_bytes())["point_launch_orbital_phase"]
    gap = float(single[1][0] - single[0][0])
    visibility = 2 * sqrt(float(single[0][1] * single[1][1]))
    residuals = []
    bound = clock["simultaneous_99pc_sign_halfwidth"]
    shots = clock["shots_per_analyzer_given_birth_herald"]
    for label in ("running_guide_records", "parked_guide_records"):
        for row in clock[label]:
            phase = (
                gap * row["clock_read"] * pi / 6 if label.startswith("running") else 0
            )
            expected = visibility * np.array([cos(phase), sin(phase)])
            counts = np.array(row["counts_X_Y_plus_minus_outside"])
            assert np.all(counts.sum(axis=1) == shots)
            residuals.extend(abs((counts[:, 0] - counts[:, 1]) / shots - expected))
    assert max(residuals) < bound
    return dict(
        observer=clock["clock_observer"],
        guide_exposure_per_appointment="pi/6",
        nine_appointment_prediction=9 * pi * gap / 6,
        nine_appointment_observed=clock["nine_appointment_phase_advance_rad"],
        nine_appointment_halfwidth=clock["nine_appointment_advance_halfwidth_rad"],
        quadratures=len(residuals),
        max_signed_error=max(residuals),
        simultaneous_bound=bound,
        input_sha256=sha256(source.read_bytes()).hexdigest(),
    )


def momentum_check():
    # This comparison is the archived Level 13 guide, separate from the electric-release charge.
    # A Poisson number of unbiased signed hops has characteristic function exp(beta*(cos(k)-1)).
    source = SOURCE.parents[1] / "guide-inertial-mass.json"
    checked = []
    for panel in json.loads(source.read_bytes())["level13_measured_guides"]:
        length = panel["ports"]
        k = 2 * pi / length
        diffusion_five_point = (32 * (1 - cos(k)) - 2 * (1 - cos(2 * k))) / (12 * k * k)
        predicted_mass = 1 / diffusion_five_point
        lo, observed, hi = panel[
            "finite_inertial_mass_five_point_interval_estimate_interval"
        ]
        assert lo < predicted_mass < hi
        checked.append(
            dict(
                ports=length,
                predicted_inertial_mass=predicted_mass,
                held_estimate=observed,
                held_interval=[lo, hi],
            )
        )
    return dict(
        domain="Commissioned historical one-lower-stock guides",
        input_sha256=sha256(source.read_bytes()).hexdigest(),
        record=checked,
    )


def pair_geometry():
    # Two equal lower stocks in a single commissioned binary contact chamber.
    # Check the two-body exchange generator against the independent jump/veto construction.
    words = list(combinations(range(12), 2))
    index = {w: i for i, w in enumerate(words)}
    h = np.zeros((len(words), len(words)))
    kernel = np.zeros_like(h)
    limit = 8.5 * len(CELL_SEAMS)
    for i, word in enumerate(words):
        for a, b in CELL_SEAMS:
            if (a in word) == (b in word):
                kernel[i, i] += 1 / len(CELL_SEAMS)
                continue
            new = tuple(sorted(set(word) ^ {a, b}))
            j = index[new]
            h[i, i] += 8.5
            h[i, j] -= 0.5
            kernel[i, j] += 1 / (17 * len(CELL_SEAMS))
    assert np.allclose(h, limit * (np.eye(len(words)) - kernel), atol=1e-12)
    assert np.allclose(h, h.T) and np.max(kernel.sum(axis=1)) <= 1
    ans = {}
    for name, point in [("neighbours", (0, 1)), ("nonneighbours", (0, 2))]:
        i = index[point]
        ans[name] = {
            "ports": point,
            "mean_contact_energy": h[i, i],
            "same_word_after_one_random_check": kernel[i, i],
            "same_word_after_two_random_checks": float(kernel[i, :] @ kernel[:, i]),
        }
    return ans


def run():
    before = preparations(ARCHIVE)
    signed = before["source"]
    manifest = ARCHIVE / signed["run"] / "manifest.json"
    assert sha256(manifest.read_bytes()).hexdigest() == signed["manifest_sha256"]
    mouth = signed["formation_mouths"][0]
    other = before["second_mouths"][0]
    degree, moments, poly, single = recover(CELL_SEAMS, mouth)
    assert recover(CELL_SEAMS, other)[-1] == single
    two = Counter()
    for a, w in single:
        for b, v in single:
            two[sp.simplify(a + b)] += w * v
    pair = sorted(two.items(), key=lambda item: float(item[0]))
    # All predictions above precede the held spectra and the phase pointer.
    data = json.loads(SOURCE.read_bytes())
    retained = data["untreated_birth_and_vacancy_spectrum"]
    assert retained["preparations"] == before
    n = retained["trials_per_bank_conditional_on_sharp_input"]
    source_mean = sum(float(e * w) for e, w in single)
    delivery = data["balanced_delivery"]
    source_to_bank = delivery["full_chamber_port_map"]
    _, _, _, bank = recover(delivery["active_matching"], source_to_bank[mouth])
    bank_mean = sum(float(e * w) for e, w in bank)
    predictions = dict(
        source_switch=source_mean,
        receiver_switch=bank_mean,
        delivery=source_mean - bank_mean,
        inverse=bank_mean - source_mean,
        matched_chambers=0,
        calibrated_extra_bank_shift=source_mean - bank_mean - 4,
    )
    held_work = {}
    for label, v in predictions.items():
        p = data["work_pointer"]["panels"][label]
        assert (
            abs(p["inferred_mean_difference"] - v)
            < p["simultaneous_99pc_halfwidth_including_step_error"]
        )
        held_work[label] = [
            v,
            p["inferred_mean_difference"],
            p["simultaneous_99pc_halfwidth_including_step_error"],
        ]
    rate_rows = []
    for beta in (0.125, 0.5, 1.0, 2.0, 4.0):
        z = evaluate(single, beta)
        rate = sum(float(e * w) * exp(-beta * float(e)) for e, w in single) / z
        rate_rows.append(
            dict(
                beta=beta,
                return_probability=z * exp(beta * KAPPA * degree),
                surprisal=-log(z),
                derivative_of_surprisal=rate,
            )
        )
    return dict(
        source=signed["source_partner"],
        second=before["second_source_partner"],
        formation_mouths=[mouth, other],
        manifest_sha256=signed["manifest_sha256"],
        held_receipt_sha256=sha256(SOURCE.read_bytes()).hexdigest(),
        equal_degree=degree,
        loop_counts=moments,
        annihilator=str(poly),
        return_surprisal=rate_rows,
        single=compare(single, retained["single_spectrum"], n),
        separated_pair=compare(pair, retained["reserved_joint_spectrum"], n),
        phase_pointer_held=held_work,
        independent_orbital_clock=orbital_clock(single),
        historical_momentum_check=momentum_check(),
        within_one_chamber_pair_control=pair_geometry(),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = run()
    path = HERE / "result.json"
    text = json.dumps(result, indent=2, allow_nan=False) + "\n"
    if args.verify:
        assert path.read_text() == text
    else:
        path.write_text(text)
    print(
        "Verified the single and pair spectra, work, clock, guide inertia and connected-pair controls."
    )
