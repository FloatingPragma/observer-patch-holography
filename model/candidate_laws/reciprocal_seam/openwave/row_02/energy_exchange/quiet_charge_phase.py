"""A two-site Ramsey comparison across undriven, completed reciprocal services."""

from cmath import phase
from fractions import Fraction
from hashlib import sha256
from itertools import pairwise
import json
from math import asin, log, pi, sqrt

import numpy as np

from model.experiments.joined_seam.replay import VACANT, WEAK_DOWN
from ....electric import CHARGE_THIRDS, ElectricField, flux_after, repair_terms
from .staged_echo import (
    CAMERAS, CLOCK, HERE, PARTNER, RECEIVER, REFERENCE, RIM, SOURCE,
    closed_loop, decode_clock, form, graph_for, staged_columns,
)


SHOTS = 1 << 20
SEED = 2026120369
MANIFEST_SHA = "4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47"
RELEASE = "20261203-electric-seams-v1"
RUN = "level202-r3000"


def authenticate():
    rows, graph = graph_for(CAMERAS, "face")
    contacts = [(SOURCE, PARTNER), (SOURCE, RECEIVER), (RECEIVER, RIM[1]),
                *pairwise(REFERENCE), *closed_loop(CLOCK)]
    assert all(b in graph[a] and a in graph[b] for a, b in contacts)
    for peer, word, depth in ((PARTNER, 18, 1), (RECEIVER, 1, 2)):
        slot = rows[SOURCE][4].index(peer)
        assert (rows[SOURCE][6][slot], rows[SOURCE][7][slot]) == (word, depth)
    camera = (CAMERAS / "face.json").read_bytes()
    record = json.loads(camera)
    assert (record["release"], record["run"]) == (RELEASE, RUN)
    assert set(CLOCK).isdisjoint([SOURCE, PARTNER, *REFERENCE, *RIM])
    aperture = json.loads((HERE / "staged-clock-aperture.json").read_bytes())
    source, = (r for r in aperture["runs"] if r["run"] == RUN)
    assert aperture["release"] == RELEASE and source["manifest_sha256"] == MANIFEST_SHA
    return sha256(camera).hexdigest()


def clock_interval(appointments):
    edges = closed_loop(CLOCK)
    clock = ElectricField(edges, dict.fromkeys(edges, 1), faces=[CLOCK])
    start = [str(clock.read(*edges[0])), "0"]
    magnetic = Fraction(0)
    for _ in range(appointments):
        before = clock.read(*edges[0])
        clock.step()
        magnetic = 3 * (clock.read(*edges[0]) - before)
    end = [str(clock.read(*edges[0])), str(magnetic)]
    return {"start": start, "end": end, "elapsed": decode_clock(end) - decode_clock(start)}


def dark_amplitudes(formation_coin, stage, appointments, source_services, receiver_services):
    edges, initial, born = form(formation_coin)
    _, _, home, peer, staged_flux = stage
    stocks = {**born, SOURCE: home, RECEIVER: peer}
    field = ElectricField(edges, {**initial, (SOURCE, RECEIVER): staged_flux})
    sequence = ([(SOURCE, PARTNER)] * source_services + [(RECEIVER, RIM[1])] * receiver_services
                + [(SOURCE, RECEIVER)])
    amplitude = 1
    initial_words = [field.read(*edge) for edge in edges]
    for _ in range(appointments):
        for a, b in sequence:
            term, = repair_terms(stocks[a], stocks[b], field.read(a, b))
            assert (term.left, term.right, term.collar) == (stocks[a], stocks[b], None)
            field.apply_term(a, b, term)
            amplitude *= term.amplitude
    assert [field.read(*edge) for edge in edges] == initial_words
    assert all(field.enclosed([a]) == CHARGE_THIRDS[s] for a, s in stocks.items())
    assert field.read(SOURCE, RECEIVER) + flux_after(home, peer, WEAK_DOWN, VACANT) == 0
    return complex(amplitude)


def bright_probabilities(staging, propagated, marked):
    # The conjugate column of the dressed write reads the original blank.
    # The second analyzer applies -i to the receiver component before return.
    weighted = staging.conj() * propagated
    probabilities = []
    for analyzer in (1, -1j):
        components = weighted * [analyzer, 1]
        result = sum(abs(components) ** 2) if marked else abs(sum(components)) ** 2
        probabilities.append(float(np.clip(result, 0, 1)))
    return probabilities


def quiet_study():
    camera_sha = authenticate()
    # The 14-appointment result is reserved before constructing any detector counts.
    # In each alternative the same contacts execute with the same coarse guard.
    plans = [
        ("launch", 0, 3, 1, 0, 0, False),
        ("dark_4", 4, 3, 1, 0, 0, False),
        ("dark_9", 9, 3, 1, 0, 0, False),
        ("dark_14_reserved", 14, 3, 1, 0, 0, False),
        ("dark_9_service_counts_exchanged", 9, 1, 3, 0, 0, False),
        ("receiver_positive_quarter", 9, 3, 1, 1, 0, False),
        ("receiver_negative_quarter", 9, 3, 1, -1, 0, False),
        ("common_quarter", 9, 3, 1, 1, 1, False),
        ("marked_quarter", 9, 3, 1, 1, 0, True),
    ]
    banks = len(plans) * 2 * 2
    probability_error = sqrt(log(2 * banks / .01) / (2 * SHOTS))
    xy_error = 2 * sqrt(2) * probability_error
    rng = np.random.default_rng(SEED)
    columns = staged_columns()
    assert [s[3] for s in columns] == [WEAK_DOWN, VACANT]
    staging = np.array([complex(v) for v in columns.values()])
    records = []
    for coin in (0, 1):
        for name, wait, at_source, at_receiver, receiver_turn, source_turn, marked in plans:
            hand = clock_interval(wait)
            propagators = [dark_amplitudes(coin, stage, wait, at_source, at_receiver) for stage in columns]
            assert propagators == [1, 1] and hand["elapsed"] == wait
            # Signed diagonal calibration at the endpoint preserves every sharp
            # charge and flux. It is an applied analyzer control outside the hold.
            turns = np.array([1j ** receiver_turn, 1j ** source_turn])
            p = bright_probabilities(staging, staging * propagators * turns, marked)
            ideal_xy = 2 * np.array(p) - 1
            z = 1j ** (receiver_turn - source_turn)
            np.testing.assert_allclose(ideal_xy, [0, 0] if marked else [z.real, z.imag], atol=1e-14)
            counts = rng.binomial(SHOTS, p)
            measured = complex(*(2 * counts / SHOTS - 1))
            if abs(measured) <= xy_error:
                angle = radius = None
            else:
                angle = phase(measured)
                radius = asin(xy_error / abs(measured))
            assert (angle is None) == marked
            row = {"setting": name, "formation_coin": coin, "clock": hand,
                   "services_source_receiver_shared": [wait * at_source, wait * at_receiver, wait],
                   "native_dark_products_receiver_source": [int(v.real) for v in propagators],
                   "supplied_quarters_receiver_source": [receiver_turn, source_turn], "marked": marked,
                   "ideal_bright_XY": p, "simulated_bright_counts_XY": counts.tolist(),
                   "measured_visibility": abs(measured),
                   "measured_phase_rad_mod_two_pi": angle, "phase_halfwidth_rad": radius}
            if name == "launch":
                launch_angle, launch_radius = angle, radius
            elif not marked:
                delta = phase(np.exp(1j * (angle - launch_angle)))
                bound = launch_radius + radius
                row["phase_minus_launch_rad_mod_two_pi"] = delta
                row["phase_minus_launch_halfwidth_rad"] = bound
                assert abs(phase(np.exp(1j * delta) / z)) <= bound
            records.append(row)
    predictions = []
    for coin in (0, 1):
        panels = {r["setting"]: r for r in records if r["formation_coin"] == coin}
        early, middle, reserved = (panels[k] for k in ("dark_4", "dark_9", "dark_14_reserved"))
        assert middle["clock"]["elapsed"] - early["clock"]["elapsed"] == (
            reserved["clock"]["elapsed"] - middle["clock"]["elapsed"])
        # A constant differential phase rate repeats the 4→9 increment at
        # 9→14. Unit-circle composition requires no assignment of full turns.
        predict = phase(np.exp(1j * (2 * middle["measured_phase_rad_mod_two_pi"] -
                                     early["measured_phase_rad_mod_two_pi"])))
        residual = phase(np.exp(1j * (reserved["measured_phase_rad_mod_two_pi"] - predict)))
        radius = (2 * middle["phase_halfwidth_rad"] + early["phase_halfwidth_rad"] +
                  reserved["phase_halfwidth_rad"])
        assert abs(residual) <= radius
        predictions.append({"formation_coin": coin, "predicted_14_from_4_and_9_rad": predict,
                            "reserved_observed_minus_predicted_rad": residual,
                            "joint_99pc_comparison_halfwidth_rad": radius})
    return {"release": RELEASE, "run": RUN, "manifest_sha256": MANIFEST_SHA, "camera_sha256": camera_sha,
            "source_receiver_original_partner": [SOURCE, RECEIVER, PARTNER], "clock_face": CLOCK,
            "seed": SEED, "copies_per_quadrature_conditional_on_herald": SHOTS,
            "conditional_preparation": "Lower at source, upper at held partner. Each formation coin with this "
                                       "charge choice has probability 1/4 on the specified double-vacancy input.",
            "number_of_count_banks": banks, "simultaneous_99pc_probability_halfwidth": probability_error,
            "simultaneous_99pc_complex_quadrature_radius": xy_error, "panels": records,
            "constant_differential_rate_predictions": predictions,
            "scope": "Stationary same-tag alternatives on sharp final-law inputs. Each completed quiet "
                     "comparison preserves its material and electric dressing. The declared active clock face "
                     "is disjoint from all tag and holding contacts; it advances identically on both alternatives. "
                     "The coherent staged write, joint adjoint, coarse guard records, signed analyzer controls "
                     "and Bernoulli counts are a commissioned simulation. Storing a sharp intermediate path "
                     "reading enters the marked control. Phases describe the receiver relative to the source, "
                     "modulo two pi. A phase common to both alternatives cancels."}
