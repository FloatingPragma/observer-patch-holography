"""Test literal registered comparison-alternative material and the missing specimen."""

import argparse
import json
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate
from model.experiments.mamenas_visser_formation import dynamic_slice as formation

from ...observer_atlas.smart_batch.records import counts, digest, radius
from ..delayed_field_apertures import __main__ as delayed
from ..formed_source_work import __main__ as formed
from ..native_phase_reference import __main__ as previous
from ..ordinary_loop_pickup import __main__ as ordinary
from ..phase_even_work_pickup import __main__ as heat
from ..retained_boundary_delay import __main__ as retained
from ..source_removed_field import __main__ as resources

HERE = Path(__file__).parent
OUT = HERE / "records.json"
STATIONS = (315131, 315139)
SHOTS = 2**18
STOPS = (1, 3, 4, 7)
WAITS = (0, 3)
TOL = 3e-12
RUNG = np.arange(3)
SWAP = np.eye(36).reshape(6, 6, 36).swapaxes(0, 1).reshape(36, 36)


def rounded(x):
    return np.round(x, 12).tolist()


def phase_contrast(law):
    return complex(*(law[:, 0] - law[:, 1]))


def energy_phase_laws(densities, basis):
    rungs = [abs(np.diag(basis.conj().T @ q @ basis)) for q in densities]
    phase = []
    for q in densities:
        readers = [
            [(basis[:, 1] + sign * axis * basis[:, 2]) / np.sqrt(2) for sign in (1, -1)]
            for axis in (1, 1j)
        ]
        arm = []
        for basis_pair in readers:
            p = [candidate.probability(q, np.outer(w, w.conj())) for w in basis_pair]
            arm.append(
                [
                    *p,
                    candidate.probability(q, np.outer(basis[:, 0], basis[:, 0].conj())),
                ]
            )
        phase.append(arm)
    return np.asarray(rungs), np.asarray(phase)


def delivery(left_right, operations, exchange, opened, physical_basis, seeded):
    """Run the actual registered transfer callable and separate coherent controls."""
    both = np.kron(*left_right)
    theta_coin = 0.5 if opened else 0
    if exchange == "ordinary":
        output = candidate.channel(candidate.pair_kraus(operations), both)
    elif exchange == "full_exchange":
        output = candidate.exchange_control(operations, both, float(opened))
    elif exchange in ("exchange_coin", "source_removed"):
        output = candidate.exchange_control(operations, both, theta_coin)
    else:
        product = candidate.channel(candidate.pair_kraus(operations), both)
        control = np.eye(36)
        if opened:
            sign = 1 if exchange == "coherent_plus" else -1
            control = (control + sign * 1j * SWAP) / np.sqrt(2)
        output = control @ product @ control.conj().T
    np.testing.assert_allclose(output.trace(), 1, atol=TOL, rtol=0)
    if exchange == "exchange_coin" and opened:
        # Tracing out a literal comparison sign gives this same material law.
        product = candidate.channel(candidate.pair_kraus(operations), both)
        signs = [(np.eye(36) + sign * SWAP) / 2 for sign in (-1, 1)]
        np.testing.assert_allclose(
            sum(p @ product @ p for p in signs), output, atol=TOL, rtol=0
        )
    all_local = candidate.marginals(output)
    local_energy, local_phase = energy_phase_laws(all_local, physical_basis)
    rung_meter = physical_basis @ np.diag(RUNG) @ physical_basis.conj().T
    right_meter = np.kron(np.eye(6), rung_meter)
    current = 1j * (right_meter @ SWAP - SWAP @ right_meter)
    signed = float(np.trace(current @ output).real)
    pair_basis = np.kron(physical_basis, physical_basis)
    both_energy = np.diag(pair_basis.conj().T @ output @ pair_basis).real.reshape(3, 3)
    if (
        exchange in ("ordinary", "full_exchange", "exchange_coin", "source_removed")
        or not opened
    ):
        np.testing.assert_allclose(signed, 0, atol=TOL, rtol=0)
    for right in (True, False):
        conserved = local_energy[int(right)] @ RUNG
        np.testing.assert_allclose(
            conserved,
            np.sum(both_energy * (RUNG if right else RUNG[:, None])),
            atol=TOL,
            rtol=0,
        )
    rng = np.random.default_rng(seeded)
    phase_raw = [[counts(rng, p, SHOTS).tolist() for p in q] for q in local_phase]
    np.testing.assert_array_less(
        abs(np.array(phase_raw) / SHOTS - local_phase), radius(SHOTS)
    )
    signed_bank = counts(rng, [0.5 - signed / 4, 0.5 + signed / 4], SHOTS)
    return output, {
        "left_and_right_rung_probabilities": rounded(local_energy),
        "left_and_right_phase_X_Y_plus_minus_ground": rounded(local_phase),
        "joint_rung_law": rounded(both_energy),
        "signed_boundary_commutator": round(signed, 12),
        "independent_phase_bank_draws": phase_raw,
        "independent_signed_commutator_outcomes": signed_bank.tolist(),
    }


def metered_sharp_pair(source, count, basis, operators, tables):
    """Use sharp ranks as separate work cohorts, with both local turn reserves."""
    ground = np.outer(basis[:, 0], basis[:, 0].conj())
    out = {}
    for r in (1, 2):
        deposit = np.outer(basis[:, r], basis[:, r].conj())
        start = (deposit, ground) if source == 0 else (ground, deposit)
        shifted = candidate.exchange_control(operators, np.kron(*start), 0.5)
        unitary = sum(operators)
        at_reference = np.kron(unitary @ basis, unitary @ basis)
        p = abs(np.diag(at_reference.conj().T @ shifted @ at_reference)).reshape(3, 3)
        exact = np.zeros_like(p)
        exact[0, r] = exact[r, 0] = 0.5
        np.testing.assert_allclose(p, exact, atol=TOL, rtol=0)
        for side in tables:
            for n, table in enumerate(side):
                rhs, remaining = np.indices((3, ordinary.LEVELS))
                np.testing.assert_array_equal(
                    table.sum(axis=0) * (rhs + remaining != n + ordinary.COLD_STORE), 0
                )
        raw = {}
        for s in STATIONS:
            rng = np.random.default_rng([s, 315151, source, r, count])
            measured = counts(rng, p, SHOTS)
            ends = np.zeros((2, 3, ordinary.LEVELS), dtype=np.int64)
            for left, right in np.argwhere(measured):
                launches = int(measured[left, right])
                for end, read in enumerate((left, right)):
                    readings = counts(rng, tables[end][read], launches)
                    np.testing.assert_array_equal(
                        heat.corrected_histogram(readings, ordinary.COLD_STORE)[read],
                        launches,
                    )
                    ends[end] += readings.sum(axis=0)
            raw[str(s)] = {
                "corrected_joint_rung_counts": measured.tolist(),
                "final_rungs_and_reserves": ends.tolist(),
            }
        out[str(r)] = {"joint_corrected_rungs": rounded(p), "reserve_banks": raw}
    return out


def acquire():
    topology, archive, *_ = ordinary.closed.enroll()
    endpoints = (ordinary.SOURCE, ordinary.PICKUP)
    by_row = {o["row"]: i for i, o in enumerate(topology["enrolled_owners"])}
    refs = [retained.local_clock(owner, (1, 8), 315145) for owner, _ in endpoints]
    axes = [ref[0] for ref in refs]
    np.testing.assert_array_equal(*axes)
    common = axes[0]
    basis = np.vstack((np.zeros((3, 3)), common))
    positive = basis[:, 1:] @ basis[:, 1:].conj().T
    clock = formed.rotation((1, 8), ordinary.CAL_COUNT, 1)
    edge, _ = heat.contact(topology, by_row, *endpoints)
    ops = [formation.operators(*edge, n, 8) for n in range(9)]
    gates = [formed.rotation(edge, n, 1) for n in range(9)]
    sharp = resources.turn_meters(axes, gates)
    meters = {
        str(i): {
            str(n): metered_sharp_pair(i, n, basis, k, sharp[n])
            for n, k in enumerate(ops)
        }
        for i in (0, 1)
    }
    old = json.loads(delayed.OUT.read_text())
    held = {row["date"]: row["books"] for row in old["held_dates"]}
    ground = np.outer(basis[:, 0], basis[:, 0].conj())
    panels = []

    def booking(**rec):
        if rec["lag"]:
            return
        date = rec["start"]
        ports = [
            ordinary.get_stock(topology, rec, by_row[row], p, 1) for row, p in endpoints
        ]
        slots = {}
        for seed, word in held[date].items():
            fixed = word["complete_gateway_word"]
            book = {}
            for src, stock in enumerate(ports):
                book[str(src)] = {}
                for wait in WAITS:
                    reference = {}
                    for t in STOPS:
                        index = fixed[t - 1].bit_count()
                        elapsed = min(wait, t)
                        pulse = np.linalg.matrix_power(clock, elapsed) @ stock
                        source = np.r_[np.zeros(3), pulse]
                        admitted, local = candidate.lueders(
                            np.outer(source, source.conj()), positive
                        )
                        assert admitted > 0
                        pair = [ground, ground]
                        pair[src] = local
                        opened = t > wait
                        recorded = {}
                        out = {}
                        for i, arm in enumerate(
                            (
                                "ordinary",
                                "exchange_coin",
                                "full_exchange",
                                "coherent_plus",
                                "coherent_minus",
                                "source_removed",
                            )
                        ):
                            preparation = (
                                [ground, ground] if arm == "source_removed" else pair
                            )
                            output, laws = delivery(
                                preparation,
                                ops[index],
                                arm,
                                opened,
                                sum(ops[index]) @ basis,
                                [315149, date, int(seed), src, wait, t, i],
                            )
                            out[arm] = output
                            recorded[arm] = laws
                        if opened:
                            source_p = energy_phase_laws([local], basis)[1][0]
                            undelayed_source = np.r_[np.zeros(3), stock]
                            _, undelayed_local = candidate.lueders(
                                np.outer(undelayed_source, undelayed_source.conj()),
                                positive,
                            )
                            undelayed_p = energy_phase_laws([undelayed_local], basis)[
                                1
                            ][0]
                            np.testing.assert_allclose(
                                phase_contrast(source_p),
                                phase_contrast(undelayed_p)
                                * np.exp(-1j * elapsed * refs[src][1]["gap_radians"]),
                                atol=TOL,
                                rtol=0,
                            )
                            half_phase = recorded["exchange_coin"][
                                "left_and_right_phase_X_Y_plus_minus_ground"
                            ][1 - src]
                            full_phase = recorded["full_exchange"][
                                "left_and_right_phase_X_Y_plus_minus_ground"
                            ][1 - src]
                            np.testing.assert_allclose(
                                half_phase,
                                np.c_[source_p[:, :2] / 2, np.full(2, 0.5)],
                                atol=1e-11,
                                rtol=0,
                            )
                            np.testing.assert_allclose(
                                full_phase, source_p, atol=1e-11, rtol=0
                            )
                            pickup = np.array(
                                recorded["exchange_coin"][
                                    "left_and_right_rung_probabilities"
                                ][1 - src]
                            )
                            np.testing.assert_allclose(
                                admitted * (pickup @ RUNG), 0.5, atol=TOL, rtol=0
                            )
                            for arm in ("coherent_plus", "coherent_minus"):
                                for m, c in zip(
                                    candidate.marginals(out[arm]),
                                    candidate.marginals(out["exchange_coin"]),
                                    strict=True,
                                ):
                                    np.testing.assert_allclose(m, c, atol=TOL, rtol=0)
                            plus = recorded["coherent_plus"][
                                "signed_boundary_commutator"
                            ]
                            minus = recorded["coherent_minus"][
                                "signed_boundary_commutator"
                            ]
                            np.testing.assert_allclose(
                                [plus, minus],
                                [
                                    np.trace(
                                        local @ (basis @ np.diag(RUNG) @ basis.conj().T)
                                    ).real
                                    * (1 - 2 * src),
                                    np.trace(
                                        local @ (basis @ np.diag(RUNG) @ basis.conj().T)
                                    ).real
                                    * (2 * src - 1),
                                ],
                                atol=1e-11,
                                rtol=0,
                            )
                        reference[str(t)] = {
                            "fixed_posted_count": index,
                            "source_native_clock_visits": elapsed,
                            "clock_phase_radians_per_visit": refs[src][1][
                                "gap_radians"
                            ],
                            "positive_band_admission_and_ground_refusal": [
                                round(admitted, 12),
                                round(1 - admitted, 12),
                            ],
                            "admission_refusal_counts": counts(
                                np.random.default_rng(
                                    [315157, date, int(seed), src, wait, t]
                                ),
                                [admitted, 1 - admitted],
                                SHOTS,
                            ).tolist(),
                            "source_phase_X_Y_at_launch": rounded(
                                energy_phase_laws([local], basis)[1][0]
                            ),
                            "outcomes": recorded,
                        }
                    book[str(src)][str(wait)] = reference
            slots[seed] = {"fixed_ordinary_word": fixed, "controls": book}
        panels.append({"date": date, "held_words": slots})

    replay = ordinary.routes.run(
        tuple(d - 1 for d in sorted(held)),
        topology=topology,
        source=archive,
        record_booking=booking,
    )
    return {
        "design_sha256": digest(HERE / "DESIGN.md"),
        "literal_candidate_sha256": digest(Path(candidate.__file__)),
        "literal_formation_sha256": digest(Path(formation.__file__)),
        "ordinary_phase_interface_sha256": digest(previous.OUT),
        "long_held_ordinary_record_sha256": digest(delayed.OUT),
        "archive_comparison_and_terminal_bits": [
            replay["original_distinct_comparison_bits_checked"],
            replay["original_terminal_bits_checked"],
        ],
        "endpoint_marked_clock_references": [c for _, c in refs],
        "local_reserve_qualified_joint_rung_work": meters,
        "phase_bank_size_given_positive_admission": SHOTS,
        "held": panels,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    data = json.dumps(acquire(), allow_nan=False, separators=(",", ":")) + "\n"
    if parser.parse_args().write:
        OUT.write_text(data)
    elif data != OUT.read_text():
        raise SystemExit("The live material/specimen receipt differs from replay")
    print(
        "Verified the registered material transfer and substituted comparison-specimen controls"
    )
