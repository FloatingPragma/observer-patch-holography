"""Charge-endpoint energy readouts across three booked dressed contacts."""

import argparse
import json
from collections import deque
from itertools import product
from math import cos, log, pi, sin, sqrt

import numpy as np
from scipy.linalg import expm

from measure import HERE, LOAD, RELEASE, fetch, prepare, swap_term
from model.candidate_laws.reciprocal_seam.electric import repair_terms

ROUNDS = 256
SHOTS = 2**19
SEED = 202612089001
PHASES = {
    "even": 0,
    "odd": pi,
    "plus_quarter": pi / 2,
    "minus_quarter": -pi / 2,
    "held_positive": pi / 3,
    "held_negative": -pi / 3,
}


def apparatus(radius):
    stations, edges, stocks, release = fetch(radius)
    sites, bonds = sorted(stocks), sorted(edges)
    live = [tuple(sorted(stations[i : i + 2])) for i in range(3)]

    def encode(labels, fields):
        return tuple(labels[u] for u in sites) + tuple(fields[e] for e in bonds)

    def flip(key, edge):
        i, j = [sites.index(u) for u in edge]
        k = len(sites) + bonds.index(edge)
        t = swap_term(key[i], key[j], key[k])
        out = list(key)
        out[i], out[j], out[k] = t.left, t.right, t.flux
        return tuple(out)

    prepared = {
        (a, b): encode(*prepare(stations, edges, stocks, (a, b, 0))[:2])
        for a, b in product(range(2), repeat=2)
    }
    basis = list(prepared.values())
    pending = deque(basis)
    while pending:
        key = pending.popleft()
        for edge in live:
            if edge not in edges:
                continue
            out = flip(key, edge)
            if out not in basis:
                basis.append(out)
                pending.append(out)
    assert len(basis) == (6 if live[1] in edges else 4)
    d = len(basis)
    identity = np.eye(d)
    energy = np.zeros((d, d))
    electric = np.diag([sum(f * f for f in key[len(sites) :]) / 18 for key in basis])
    swap = {}
    for edge in bonds:
        i, j = map(sites.index, edge)
        h = identity.copy() / 2
        for k, key in enumerate(basis):
            other = flip(key, edge)
            if other in basis:
                h[basis.index(other), k] -= 0.5
            h[k, k] += 8 * (LOAD[key[i]] - LOAD[key[j]]) ** 2
        energy += h
        if edge in live:
            swap[edge] = identity - 2 * h
            assert np.allclose(swap[edge] @ swap[edge], identity)
    h = [(identity - swap[e]) / 2 if e in swap else np.zeros((d, d)) for e in live]
    # Each admitted launched stock configuration has singly occupied contacts.
    for key in basis:
        for u, v in live:
            if (u, v) not in edges:
                continue
            f = key[len(sites) + bonds.index((u, v))]
            a, b = key[sites.index(u)], key[sites.index(v)]
            (t,) = repair_terms(a, b, f)
            assert (t.left, t.right, t.flux, t.collar, t.amplitude) == (
                a,
                b,
                f,
                None,
                1,
            )
    return (release, stations, sites, bonds, live, basis, prepared, h, energy, electric)


def energy_readout(wave, basis, sites, edge, h, first):
    # Calibrated endpoint phase and half exchange. Count only unequal stocks.
    i, j = map(sites.index, edge)
    at_first = sites.index(first)
    accepted = np.array([w[i] != w[j] and w[at_first] == 5 for w in basis])
    shifted = wave * np.array([-1j if w[at_first] == 5 else 1 for w in basis])
    mixed = shifted + (-1j - 1) * (h @ shifted)
    p = float(np.sum(abs(mixed[accepted]) ** 2))
    assert abs(p - np.vdot(wave, h @ wave).real) < 1e-12
    return min(1.0, max(0.0, p))


def acquire(radius):
    record, stations, sites, bonds, live, basis, prepared, h, energy, electric = (
        apparatus(radius)
    )
    identity = np.eye(len(basis))
    bridge = live[1] in bonds
    rng = np.random.default_rng(SEED + radius)

    def pulse(g, angle):
        return identity + np.expm1(-1j * angle) * g

    alpha = pi / ROUNDS
    shelf = pulse(h[0], alpha / 2) @ pulse(h[2], alpha / 2)
    period = shelf @ pulse(h[1], alpha) @ shelf
    actual = np.linalg.matrix_power(period, ROUNDS)
    blocked = np.linalg.matrix_power(shelf @ shelf, ROUNDS)
    total = sum(h)
    ideal = expm(-1j * pi * total)
    law_error = float(np.linalg.norm(actual - ideal, 2))
    assert law_error < 0.00005
    assert np.max(abs(actual.conj().T @ actual - identity)) < 1e-12
    operations = {
        "open": actual,
        "bridge_blocked": blocked,
        "open_then_reverse": actual.conj().T @ actual,
        "ordinary_quiet": identity,
    }

    def source(receiver, theta):
        state = np.zeros(len(basis), complex)
        for (a, b), key in prepared.items():
            amp = ([1.0, 0.0] if receiver == "sharp" else [2**-0.5] * 2)[a]
            state[basis.index(key)] = amp * np.exp(1j * b * theta) / sqrt(2)
        return state

    def read(w, edge):
        if edge == 1 and not bridge:
            return 0.0
        return energy_readout(w, basis, sites, live[edge], h[edge], stations[edge])

    rows = []
    for receiver in ("even", "sharp"):
        for phase, theta in PHASES.items():
            w = source(receiver, theta)
            for setting, U in operations.items():
                if setting != "open" and phase not in (
                    "odd",
                    "plus_quarter",
                    "minus_quarter",
                ):
                    continue
                out = U @ w
                in_p = np.array([read(w, j) for j in range(3)])
                out_p = np.array([read(out, j) for j in range(3)])
                phase_seam = np.array(
                    [1j if k[sites.index(stations[2])] == 5 else 1 for k in basis]
                )
                phase_prob = read(w * phase_seam, 2)
                assert abs(2 * phase_prob - 1 - sin(theta)) < 1e-12
                source_phase_count = int(rng.binomial(SHOTS, phase_prob))
                ic = rng.binomial(SHOTS, in_p)
                oc = rng.binomial(SHOTS, out_p)
                # A separate sharp joint electric receiver records all seams
                # against the same primary reference before and after the booking.
                fvals = np.diag(electric)
                fi = rng.multinomial(SHOTS, abs(w) ** 2 / np.sum(abs(w) ** 2))
                fo = rng.multinomial(SHOTS, abs(out) ** 2 / np.sum(abs(out) ** 2))

                def budget(y):
                    return np.array(
                        [np.vdot(y, g @ y).real for g in (sum(h), energy, electric)]
                    )

                delta = out_p - in_p
                if setting == "open":
                    prediction = np.vdot(ideal @ w, h[0] @ (ideal @ w)).real - in_p[0]
                    assert abs(prediction - delta[0]) < 2 * law_error + 1e-12
                else:
                    assert np.max(abs(delta[[0, 2]])) < 1e-12
                rows.append(
                    {
                        "receiver": receiver,
                        "phase": phase,
                        "setting": setting,
                        "expected_initial_clicks_per_copy": in_p.tolist(),
                        "expected_final_clicks_per_copy": out_p.tolist(),
                        "source_signed_quadrature_counts": source_phase_count,
                        "before_endpoint_counts": ic.tolist(),
                        "after_endpoint_counts": oc.tolist(),
                        "field_levels_by_dressed_word": fvals.tolist(),
                        "before_field_counts_by_word": fi.tolist(),
                        "after_field_counts_by_word": fo.tolist(),
                        "recorded_field_gain": float((fo - fi) @ fvals / SHOTS),
                        "expected_contact_gains": delta.tolist(),
                        "recorded_contact_gains": ((oc - ic) / SHOTS).tolist(),
                        "initial_energy_chamber_full_contact_field": budget(w).tolist(),
                        "change_energy_chamber_full_contact_field": (
                            budget(out) - budget(w)
                        ).tolist(),
                    }
                )
    # Calibration by three reference banks before evaluating withheld phases.
    # The response is affine in Re/Im of the source off-diagonal element.
    predictions = []
    for receiver in ("even", "sharp"):
        outcomes = {
            x["phase"]: x
            for x in rows
            if x["receiver"] == receiver and x["setting"] == "open"
        }
        gains = {n: r["expected_contact_gains"][0] for n, r in outcomes.items()}
        g0, g1 = gains["even"], gains["odd"]
        quadr = gains["plus_quarter"] - (g1 + g0) / 2
        for n in ("held_positive", "held_negative", "minus_quarter"):
            theta = PHASES[n]
            q = (1 - cos(theta)) / 2
            law = (1 - q) * g0 + q * g1 + quadr * sin(theta)
            assert abs(law - gains[n]) < 1e-12
            measured = {
                key: r["recorded_contact_gains"][0] for key, r in outcomes.items()
            }
            qhat = outcomes[n]["before_endpoint_counts"][2] / SHOTS
            shat = 2 * outcomes[n]["source_signed_quadrature_counts"] / SHOTS - 1
            coefficients = (1 - qhat - shat / 2, qhat - shat / 2, shat)
            predicted = np.dot(
                coefficients, [measured[x] for x in ("even", "odd", "plus_quarter")]
            )
            predictions.append(
                dict(
                    receiver=receiver,
                    phase=n,
                    source_odd_probability=q,
                    predicted_from_source_and_calibration_counts=float(predicted),
                    measured_receiver_gain=measured[n],
                    coefficient_absolute_sum=sum(abs(v) for v in coefficients),
                    signed_source_fringe=sin(theta),
                    gain_from_energy_only=(1 - q) * g0 + q * g1,
                    including_signed_fringe=law,
                    reference_phase_sine_coefficient=quadr,
                )
            )
    # Four full native exchanges interchange the two pairs on a connected path.
    route = identity
    if bridge:
        for j in (1, 0, 2, 1):
            route = (identity - 2 * h[j]) @ route
        for a, b in prepared:
            assert np.argmax(route[:, basis.index(prepared[a, b])]) == basis.index(
                prepared[b, a]
            )
        assert np.max(abs(route @ route - identity)) < 1e-12
    routed = []
    route_rng = np.random.default_rng(SEED + 100000 + radius)
    for receiver in ("even", "sharp"):
        for phase, theta in PHASES.items():
            w = source(receiver, theta)
            out = route @ w
            initial = [read(w, j) for j in (0, 2)]
            final = [read(out, j) for j in (0, 2)]
            if bridge:
                np.testing.assert_allclose(final, initial[::-1], atol=1e-12)
            else:
                np.testing.assert_allclose(final, initial, atol=1e-12)
            ic = route_rng.binomial(SHOTS, initial)
            oc = route_rng.binomial(SHOTS, final)

            def change(g):
                return float(np.vdot(out, g @ out).real - np.vdot(w, g @ w).real)

            routed.append(
                dict(
                    receiver=receiver,
                    phase=phase,
                    opening=bridge,
                    input_counts_receiver_source=ic.tolist(),
                    output_counts_receiver_source=oc.tolist(),
                    gain_receiver_source=((oc - ic) / SHOTS).tolist(),
                    predicted_gain_receiver_source=(np.array(final) - initial).tolist(),
                    full_registered_contact_change=change(energy),
                    field_change=change(electric),
                    connector_contact_change=change(h[1]),
                )
            )
    return dict(
        routed_load=routed,
        provenance=record,
        bridge_enrolled=bridge,
        basis_size=len(basis),
        operator_error=law_error,
        contact_address_order=record["birth_ends_in_face_order"][:4],
        predictions=predictions,
        rows=rows,
    )


def result():
    cuts = [acquire(r) for r in (2582, 3000, 7904)]
    n = sum(len(c["rows"]) * 9 + len(c["routed_load"]) * 4 for c in cuts)
    eps = sqrt(log(2 * n / 0.01) / (2 * SHOTS))
    for c in cuts:
        for r in c["routed_load"]:
            assert (
                np.max(
                    abs(
                        np.array(r["gain_receiver_source"])
                        - r["predicted_gain_receiver_source"]
                    )
                )
                < 2 * eps
            )
        for r in c["predictions"]:
            # All three gain calibrations have magnitude at most one.
            # Absolute q- and sine-derivatives are each bounded by two.
            allowance = (2 * r["coefficient_absolute_sum"] + 6) * eps
            r["simultaneous_99_prediction_halfwidth"] = allowance
            assert (
                abs(
                    r["predicted_from_source_and_calibration_counts"]
                    - r["measured_receiver_gain"]
                )
                < allowance + 2 * eps
            )
        for x in c["rows"]:
            measured = np.array(x["recorded_contact_gains"])
            exact = np.array(x["expected_contact_gains"])
            assert np.max(abs(measured - exact)) < 2 * eps
            ferr = 2 * eps * np.ptp(x["field_levels_by_dressed_word"])
            x["field_gain_99_halfwidth"] = ferr
            assert (
                abs(
                    x["recorded_field_gain"]
                    - x["change_energy_chamber_full_contact_field"][2]
                )
                < ferr + 1e-12
            )
    return dict(
        release=RELEASE,
        exchange_dial_per_enrolled_contact=pi,
        split_rounds=ROUNDS,
        shots_per_bank=SHOTS,
        seed=SEED,
        banks=n,
        simultaneous_99_gain_halfwidth=2 * eps,
        cuts=cuts,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    out = result()
    path = HERE / "collision-load.json"
    if args.verify:
        assert out == json.loads(path.read_bytes())
    else:
        path.write_text(json.dumps(out, indent=2) + "\n")
    print(
        [
            (c["provenance"]["run"], c["bridge_enrolled"], c["operator_error"])
            for c in out["cuts"]
        ]
    )
    print("simultaneous halfwidth", out["simultaneous_99_gain_halfwidth"])
