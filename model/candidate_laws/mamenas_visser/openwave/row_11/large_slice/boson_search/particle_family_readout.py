"""Test signed spin-one and neutral phase assignments on original marked-port readings."""

import json
from itertools import combinations, permutations
from math import log, sqrt

import numpy as np
from scipy.linalg import block_diag, expm

from model.candidate_laws.mamenas_visser import candidate as law
from model.experiments.mamenas_visser_formation import dynamic_slice as sim
from ....row_22.archive_colour_families import measure as archive
from ....row_22.lean_10m_evidence.collective_readout import recorded_owners
from ....row_29.lean_10m_evidence.shared_polarimeter import booked_words
from ..collective_port_current import address_response
from ..current_matter_readout import coordinates, isolated_basis


def marked_chart(center):
    """Orient the test with early nonparallel rotations on the center's sole marked port."""
    (port,) = (p for p in range(12) if center["sector_word"] >> p & 1)
    axes, settings = [], []
    for sweep, words in enumerate(booked_words(center)):
        indices = range(30) if sweep % 2 == 0 else reversed(range(30))
        for k in indices:
            edge = law.LABELLING[k]
            if port not in edge or not words[k]:
                continue
            rotation = sim.rotation(*edge, int(words[k]).bit_count())[3:, 3:].real
            skew = (rotation - rotation.T) / 2
            axis = skew[[2, 0, 1], [1, 2, 0]]
            if np.linalg.norm(axis) < 1e-12:
                continue
            axis = axis / np.linalg.norm(axis)
            if axes and np.linalg.norm(np.cross(axes[0], axis)) < 1e-10:
                continue
            axes.append(axis)
            settings.append({"sweep": sweep + 1, "pair": list(edge), "bank": int(words[k])})
            if len(axes) == 2:
                z = np.cross(*axes)
                z /= np.linalg.norm(z)
                y = np.cross(z, axes[0])
                return port, settings, np.stack((axes[0], y, z))
    raise ValueError("No enrolled two-axis reference on center marked port")


def marked_records(owner):
    """Reconstruct every addressed native terminal probability and verify both archived draws."""
    sectors = (owner["sector_word"] >> np.arange(12)) & 1
    marked = np.flatnonzero(sectors)
    clicks = np.frombuffer(bytes.fromhex(owner["clicks_hex"]), dtype="<u2").reshape(1000, 2)
    posts = [(edge, edge) for edge in law.LABELLING] + [(pair, (p,)) for p, pair in owner["gateways"]]
    stock = np.repeat(np.eye(3)[:1], 12, axis=0)
    draw = sim.wide_draws(202)
    held, bits = [], []
    for sweep, banks in enumerate(booked_words(owner)):
        internal = range(30) if sweep % 2 == 0 else range(29, -1, -1)
        for k in (*internal, 30, 31, 32):
            pair, ports = posts[k]
            rot = sim.rotation(*pair, int(banks[k]).bit_count())
            assert not np.any(rot.imag)
            for port in ports:
                start = 3 * sectors[port]
                stock[port] = rot[start : start + 3, start : start + 3].real @ stock[port]
        reading = (clicks[sweep, :, None] >> np.arange(12)) & 1
        draws = draw(sweep, sim.READER, 0, (int(owner["owner"]),), 24).reshape(2, 12)
        np.testing.assert_array_equal(draws < 1 - stock[:, 0] ** 2, reading)
        if sweep >= 500:
            held.extend(stock[marked].copy())
            bits.extend(reading[:, marked].T)
    return marked.tolist(), np.array(held), np.array(bits)


def neutral_stabilizer(cartan):
    """Find a colour-singlet prepared reference with a unique mixed fixed-vector direction."""
    odd, _, projectors, _ = address_response()
    zero = np.zeros((3, 3))
    currents = odd + np.array([block_diag(1j * proj, zero) for proj in projectors])
    central = currents.sum(axis=0) / (4j)
    weak = block_diag(zero, cartan)
    brackets = np.array([a @ b - b @ a for a, b in combinations(currents, 2)])
    weak_basis = isolated_basis(brackets, slice(3, 6))
    fit = coordinates(weak_basis).T
    target = coordinates([cartan]).ravel()
    np.testing.assert_allclose(fit @ np.linalg.lstsq(fit, target, rcond=None)[0], target, atol=1e-13)
    np.testing.assert_allclose(central, block_diag(np.eye(3), zero), atol=2e-14)
    # Thus the neutral response Gram on ANY one-probe vector is diagonal.
    # Opposite generator contributions cannot cancel to select a mixed line.
    np.testing.assert_allclose(central @ weak, 0, atol=2e-14)

    # Compose four retained probes on their declared branches. The first three
    # occupy an antisymmetric determinant on colour; the fourth occupies the
    # lowest weight of the weak triplet. This joint preparation is supplied.
    determinant = np.zeros((3, 3, 3))
    for i, j, k in permutations(range(3)):
        determinant[i, j, k] = np.linalg.det(np.eye(3)[[i, j, k]]) / sqrt(6)

    def colour_sum(h):
        return sum(np.moveaxis(np.tensordot(h, determinant, axes=(1, j)), 0, j) for j in range(3))

    for h in isolated_basis(brackets, slice(0, 3)):
        np.testing.assert_allclose(colour_sum(h), 0, atol=2e-13)
    v = np.linalg.eigh(cartan)[1][:, 0]
    phi = np.kron(determinant.ravel(), v)
    responses = np.column_stack(
        (
            np.kron(colour_sum(central[:3, :3]).ravel(), v)
            + np.kron(determinant.ravel(), central[3:, 3:] @ v),
            np.kron(determinant.ravel(), cartan @ v),
        )
    )
    gram = (responses.conj().T @ responses).real
    np.testing.assert_allclose(gram, [[9, -3], [-3, 1]], atol=2e-13, rtol=0)
    np.testing.assert_allclose(responses @ [1 / 3, 1], 0, atol=2e-13)
    np.testing.assert_allclose(responses @ [1 / 3, -1], 2 * phi, atol=2e-13)
    # A supplied coherent path reference reads the complex return. Compute
    # each actual stock's turn, including the colour-det phase on all three.
    rates = []
    for a, b in ((1 / 3, 1), (1 / 3, -1), (-1 / 3, 1)):
        phase = np.pi / 4
        first = expm(1j * phase * a * central[:3, :3])
        final = expm(1j * phase * (a * central[3:, 3:] + b * cartan))
        coloured = determinant
        for j in range(3):
            coloured = np.moveaxis(np.tensordot(first, coloured, axes=(1, j)), 0, j)
        ret = np.vdot(phi, np.kron(coloured.ravel(), final @ v))
        rates.append(float(np.clip((1 + ret.imag) / 2, 0, 1)))
    np.testing.assert_allclose(rates, [0.5, 1, 0], atol=2e-14)
    shots = 2**16
    stations = {
        str(seed): np.random.default_rng(seed).binomial(shots, rates).tolist()
        for seed in (411821, 411833)
    }
    return {
        "one_code_neutral_mixed_gram_coefficient_zero_for_every_input": True,
        "joint_material": "three colour-branch stocks in a determinant and one lowest weak triplet weight",
        "gram_order_central_weak": gram.round(12).tolist(),
        "stabilized_central_weak_coefficients": ["1/3", "1"],
        "displaced_central_weak_coefficients": ["1/3", "-1"],
        "prepared_quadrature_fixed_displaced_inverse_rates": np.round(rates, 9).tolist(),
        "fresh_comparator_clicks_by_station": stations,
        "fresh_prepared_trials_per_arm": shots,
    }


def run():
    owners = recorded_owners()
    p, settings, chart = marked_chart(owners[0])
    tx, ty, tz = [1j * law.hat(a) for a in chart]
    ladders = [(tx + sign * 1j * ty) / sqrt(2) for sign in (1, -1)]
    outcomes, central_bits, source_rows = [], [], []
    for owner in owners:
        marked, held, readings = marked_records(owner)
        source_rows.append({"row": owner["reported_row"], "marked_ports": marked})
        outcomes.extend(held)
        central_bits.extend(readings)
    stock, y = np.array(outcomes), np.array(central_bits)
    np.testing.assert_allclose(np.linalg.norm(stock, axis=1), 1, atol=2e-12, rtol=0)
    w, vectors = np.linalg.eigh(tz)
    np.testing.assert_allclose(w, [-1, 0, 1], atol=1e-13)
    positive_tag = vectors[:, 2]
    complete, successors, signed = [], [], []
    for ladder in ladders:
        # This is a deliberately prepared sharp instrument on the real marked triplet.
        # Completeness retains every failed ladder herald in the original-axis prediction.
        fail = np.eye(3) - ladder.conj().T @ ladder
        np.testing.assert_allclose(fail.conj().T @ fail, fail, atol=1e-13)
        granted, refused = stock @ ladder.T, stock @ fail.T
        successors.append(granted)
        complete.append(1 - abs(granted[:, 0]) ** 2 - abs(refused[:, 0]) ** 2)
        signed.append(abs(granted @ positive_tag.conj()) ** 2)
    np.testing.assert_allclose(successors[0], -successors[1].conj(), atol=1e-13)
    np.testing.assert_allclose(complete[0], complete[1], atol=1e-13, rtol=0)
    np.testing.assert_allclose(signed[0], (stock @ chart[2]) ** 2, atol=1e-13)
    np.testing.assert_allclose(signed[1], 0, atol=1e-27)

    # A final one-turn mixture, with the archived incoming preparations and
    # sign banks fixed. Terminal readings never feed back into the source.
    p0 = 1 - stock[:, 0] ** 2
    delta = complete[0] - p0
    denom = delta @ delta
    assert denom > 0
    scores = delta @ (y - p0[:, None]) / denom
    width = sqrt(log(4 / 0.01) / (2 * denom))
    # An independently prepared circular analyzer resolves the sign on the
    # same booked stocks. One new trial per held stock on each reader/arm.
    controls = {}
    for seed in (926733, 926737):
        counts = []
        rng = np.random.default_rng(seed)
        for probabilities in signed:
            counts.append(int(np.sum(rng.random(len(stock)) < probabilities)))
        controls[str(seed)] = counts

    # A rank-one weak Cartan turn changes a real-axis reader. Adding a common
    # phase to either sharp sector leaves this reading and every SWAP probability fixed.
    derivative = 2 * stock[:, 0] * (stock @ law.hat(chart[2]).T)[:, 0]
    neutral_rank = np.linalg.matrix_rank(np.column_stack((derivative, np.zeros(len(stock)))))
    assert neutral_rank == 1
    for phase in (np.pi / 3, -np.pi / 2):
        np.testing.assert_allclose(1 - abs(np.exp(1j * phase) * stock[:, 0]) ** 2, p0, atol=1e-14)
    pinned = json.loads(archive.RUN.read_text())["archive"]
    return {
        "archive": pinned["prefix"] + "/full.records.npz",
        "etag": pinned["objects"]["full.records.npz"]["etag"],
        "enrollment": source_rows,
        "orientation_center_row_and_port": [owners[0]["reported_row"], p],
        "orientation_bookings": settings,
        "original_binary_terminal_readings_checked": sum(
            len(bytes.fromhex(o["clicks_hex"])) // 2 * 12 for o in owners
        ),
        "held_sweeps": [501, 1000],
        "held_marked_port_dates": len(stock),
        "original_held_reader_clicks_A_B": y.sum(axis=0).tolist(),
        "max_signed_ladder_original_axis_probability_difference": round(
            float(np.max(abs(complete[0] - complete[1]))), 14
        ),
        "native_vs_complete_ladder_probability_rms_difference": round(
            float(np.sqrt(denom / len(stock))), 8
        ),
        "complete_ladder_last_turn_mixture_fraction_scores_A_B": scores.round(8).tolist(),
        "simultaneous_99_score_half_width": round(width, 8),
        "positive_circular_tag_per_start_forecasts_raise_lower": [
            round(float(a.mean()), 8) for a in signed
        ],
        "fresh_circular_tag_clicks_raise_lower_per_station": controls,
        "fresh_trials_per_station_and_sign": len(stock),
        "neutral_weak_turn_and_scalar_phase_sensitivity_rank_of_two": int(neutral_rank),
        "prepared_neutral_stabilizer": neutral_stabilizer(tz),
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, allow_nan=False))
