"""Test the fixed handed receiver against unbiased archived gateway exposures."""

import argparse
from functools import cache
import gzip
import json
from itertools import product
from pathlib import Path

import numpy as np

from ...observer_atlas.smart_batch.records import counts, digest, radius
from ..lender_field_ledger import __main__ as ledger
from ..native_handed_field import __main__ as handed
from ..native_lender_calibration import __main__ as native
from model.experiments.mamenas_visser_family_measurements.nucleons import sphere

HERE = Path(__file__).parent
RECEIPT = HERE / "records.json.gz"
SEEDS = (549107, 549133)
SHOTS = 2**24
TOL = native.TOL


@cache
def params(edge):
    return native.apparatus(edge)


def ambient(excerpt, port, sweeps):
    current = np.eye(6)
    events = []
    for slot, (p, q, edge, sign) in enumerate(sphere.steps(excerpt)[: 42 * sweeps]):
        if slot % 42 >= 30 or port not in (p, q):
            continue
        events.append([slot, list(edge), sign])
        current = params(edge)[2][int(sign < 0)] @ current
    np.testing.assert_array_equal(current.imag, 0)
    return current, events


def held_matrices(excerpts, gateway_order, source):
    edge, shared_signs, _ = source
    shared = shared_signs["external"] + shared_signs["external2"]
    out = {"prefix_0": (np.eye(6), np.eye(6), [])}
    common = np.eye(6)
    for step, sign in enumerate(shared, 1):
        common = params(edge)[2][int(sign < 0)] @ common
        out[f"prefix_{step}"] = (common, common, shared[:step])
    lender, target = gateway_order
    for n in (1, 2):
        x, x_tape = ambient(excerpts[str(target[0])], target[1], n)
        y, y_tape = ambient(excerpts[str(lender[0])], lender[1], n)
        out[f"incident_{n}"] = (x, y, [x_tape, y_tape])
    return out


def qualified_links(settings, forward, reverse, upper):
    _, _, turns, frame = settings
    clear, mark = frame[:, 0], frame[:, 3]
    if upper:
        clear, mark = clear.conj(), mark.conj()
    waves = (np.outer(clear, mark), np.outer(mark, clear))
    amplitudes = []
    for s, u in enumerate(turns):
        prepared = native.after_offer(waves[0], u, 1 - 2 * s, True)
        held = forward @ prepared @ reverse.T
        projected = np.array([np.vdot(wave, held) for wave in waves])
        projected[1] *= 1 - 2 * s
        amplitudes.append(projected)
    return np.asarray(amplitudes)


def sign_law(amplitudes, bias, copied):
    a, b = amplitudes.T
    accepted = float(np.sum(abs(amplitudes) ** 2))
    assert accepted <= 1 + TOL
    if copied:
        same = other = accepted / 2
    else:
        same = float(np.sum(abs(a + b * np.exp(1j * bias)) ** 2) / 2)
        other = accepted - same
    return np.array([same, other, 1 - accepted])


def phase_read(rng, amplitudes, clock, temperature, phase=0, copied=False):
    difference = clock[0]["spacing"] - clock[1]["spacing"]
    clock_error = clock[0]["radius"] + clock[1]["radius"]
    m = -1 if temperature else 1
    r_phase = m * handed.BIAS_STEPS * difference
    exact = amplitudes.copy()
    exact[:, 1] *= np.exp(1j * phase)
    banks = [
        counts(rng, sign_law(exact, x, copied), SHOTS) for x in (-r_phase, r_phase)
    ]
    delta = float((banks[0][0] - banks[1][0]) / SHOTS)
    actual = 0.0 if copied else float(2 * np.imag(np.vdot(exact[:, 0], exact[:, 1])))
    result = {
        "paired_reference_sign_and_rejection": [r.tolist() for r in banks],
        "readout_bias": r_phase,
        "audit_exact_quadrature": actual,
        "audit_real_coherence": float(2 * np.real(np.vdot(exact[:, 0], exact[:, 1]))),
    }
    s = np.sin(r_phase)
    used_bias_error = handed.BIAS_STEPS * clock_error
    if abs(s) > used_bias_error:
        estimate = delta / s
        # The replay fixes both rendered bias settings to the chosen clock reading.
        # Retain the independent timer calibration uncertainty for interpretation.
        error = (2 * radius(SHOTS) + abs(estimate) * used_bias_error) / (
            abs(s) - used_bias_error
        )
        assert abs(estimate - actual) <= error
        result.update({"quadrature": estimate, "radius": error})
    return result


def contour_law(gateway, local, x, y, scalar, copied):
    _, _, turns, frame = gateway
    _, _, extra_turns, extra_frame = local
    source = np.einsum("i,j,k->ijk", frame[:, 0], frame[:, 3], extra_frame[:, 0])
    outcomes = np.zeros((2, 2, 2, 2))
    for s, p, q, t in product(range(2), repeat=4):
        held = handed.retained_contact(source, 0, 1, turns, s)
        held = handed.on_port(handed.on_port(held, x, 0), y, 1)
        held[3:] *= np.exp(1j * scalar)
        if copied:
            left = np.zeros_like(held)
            left[:3] = held[:3]
            alternatives = [left, held - left]
        else:
            alternatives = [held]
        for trial in alternatives:
            visit = handed.retained_contact(trial, 0, 2, extra_turns, p)
            visit = handed.retained_contact(visit, 0, 2, extra_turns, q)
            visit = handed.retained_contact(visit, 0, 1, turns, t)
            outcomes[s, p, q, t] += np.linalg.norm(visit) ** 2
    np.testing.assert_allclose(outcomes.sum(), 1, atol=TOL, rtol=0)
    return outcomes


def phase_panel(rng, settings, auxiliary, histories):
    _, rails, turns, _ = settings
    clock = handed.independent_clock(rng, rails, turns[1])
    gap = rails[0][1] - rails[1][1]
    labs = {}
    baseline = contour_law(settings, auxiliary, np.eye(6), np.eye(6), 0, False)
    for name, (x, y, tape) in histories.items():
        wires = [qualified_links(settings, x, y, upper) for upper in (False, True)]
        np.testing.assert_allclose(wires[1], wires[0].conj(), atol=TOL, rtol=0)
        readings = [phase_read(rng, wire, clock, j) for j, wire in enumerate(wires)]
        np.testing.assert_allclose(
            0, sum(row["audit_exact_quadrature"] for row in readings), atol=TOL, rtol=0
        )
        inferred = None
        if all("quadrature" in a for a in readings):
            inferred = {
                mode: sum(
                    sign * a["quadrature"]
                    for sign, a in zip(signs, readings, strict=True)
                )
                / 2
                for mode, signs in (("charge_only", (1, 1)), ("orbital", (1, -1)))
            }
            inferred["radius"] = sum(a["radius"] for a in readings) / 2
            assert abs(inferred["charge_only"]) <= inferred["radius"]
        if name.startswith("prefix"):
            assert abs(readings[0]["audit_exact_quadrature"]) <= TOL
        alternative = contour_law(settings, auxiliary, x, y, 0, False)
        if name.startswith("prefix"):
            np.testing.assert_allclose(alternative, baseline, atol=TOL, rtol=0)
        labs[name] = {
            "observed_source_words": tape,
            "orbital_pair_banks": readings,
            "joined_signed_reads": inferred,
            "unfiltered_contact_sign_counts": counts(rng, alternative, SHOTS).tolist(),
        }
        if name in ("prefix_8", "incident_2"):
            copied = [
                phase_read(rng, wire, clock, j, copied=True)
                for j, wire in enumerate(wires)
            ]
            labs[name]["position_written"] = copied
            labs[name]["written_address_contact_sign_counts"] = counts(
                rng, contour_law(settings, auxiliary, x, y, 0, True), SHOTS
            ).tolist()
            if abs(gap) > TOL:
                controls = []
                for sign in (1, -1):
                    witness = [
                        phase_read(rng, wire, clock, j, sign * gap)
                        for j, wire in enumerate(wires)
                    ]
                    controls.append(witness)
                labs[name]["supplied_charge_phase_sensitivity"] = controls
                opposite = [
                    sum(row["audit_exact_quadrature"] for row in side) / 2
                    for side in controls
                ]
                np.testing.assert_allclose(opposite[0], -opposite[1], atol=TOL, rtol=0)
                if abs(opposite[0]) > 0.02:
                    for sign, side in zip((1, -1), controls, strict=True):
                        seen = sum(row["quadrature"] for row in side) / 2
                        uncertainty = sum(row["radius"] for row in side) / 2
                        assert seen * sign * np.sign(opposite[0]) > uncertainty
    controls = [
        contour_law(settings, auxiliary, np.eye(6), np.eye(6), sign * gap, False)
        for sign in (1, -1)
    ]
    if abs(gap) > TOL:
        predicted = controls[0][handed.ODD_BIN] - controls[1][handed.ODD_BIN]
        assert abs(predicted) > 0.01
    return {
        "independent_clock": clock,
        "hold_banks": labs,
        "contact_sensitivity_sign_banks": [
            counts(rng, law, SHOTS).tolist() for law in controls
        ],
    }


def population_endpoint_spectrum(settings, x, y, occupied):
    _, rails, turns, frame = settings
    path = [frame[:, 3], frame[:, 0]] if occupied else [frame[:, 0], frame[:, 3]]
    left, right = x @ path[0], y @ path[1]
    frame_left, frame_right = (
        (frame[:, 3:], frame[:, :3]) if occupied else (frame[:, :3], frame[:, 3:])
    )
    probabilities = np.outer(
        abs(frame_left.conj().T @ left) ** 2, abs(frame_right.conj().T @ right) ** 2
    )
    if occupied:
        for turn in turns:
            compared = np.outer(turn @ right, turn @ left)
            after = abs(frame[:, :3].conj().T @ compared @ frame[:, 3:].conj()) ** 2
            np.testing.assert_allclose(after, probabilities.T, atol=TOL, rtol=0)
    return probabilities.T if occupied else probabilities


def work_lot(rng, statuses, panels, clocks):
    energy = []
    for state in (0, 1):
        energy.append([panel[state] for panel in panels])
    node = {}
    for a, b in zip(*np.nonzero(statuses), strict=True):
        rows = []
        for gate, slot in enumerate((a, b)):
            ladder = clocks[gate]
            spacings = [a["spacing"] for a in ladder]
            errors = [a["radius"] for a in ladder]
            levels = (
                spacings[0] * np.arange(3)[:, None]
                + spacings[1] * np.arange(3)[None, :]
            )
            err = 2 * sum(errors) + 2 * sum(abs(s) for s in spacings) * radius(SHOTS)
            cold = np.diag([1.0, 0, 0])
            raw = []
            for probabilities in (
                cold,
                cold,
                energy[int(slot > 0)][gate],
                energy[int(slot > 0)][gate],
            ):
                bank = counts(rng, probabilities, SHOTS)
                raw.append(
                    {
                        "source_and_lender_rungs": bank.tolist(),
                        "work_above_cold": float(np.sum(levels * bank) / SHOTS),
                    }
                )
            assert abs(raw[3]["work_above_cold"] - raw[2]["work_above_cold"]) <= 2 * err
            rows.append(raw)
        node[f"{a}{b}"] = {
            "starts": int(statuses[a, b]),
            "held_and_terminal_energy": rows,
            "loan_and_refund_work": [
                {
                    "loan": reads[1]["work_above_cold"] - reads[0]["work_above_cold"],
                    "incident_orbital_increment": reads[2]["work_above_cold"]
                    - reads[1]["work_above_cold"],
                    "refund": reads[3]["work_above_cold"] - reads[2]["work_above_cold"],
                }
                for reads in rows
            ],
            "loaned": [bool(a), bool(b)],
            "refunded": [bool(a == 2), bool(b == 2)],
        }
    return node


def acquire(archive):
    previous = json.loads(gzip.decompress(native.RECEIPT.read_bytes()))
    excerpts, _, sources = native.enroll(archive, previous)
    assert excerpts == previous["archive_excerpts"]
    orders = (*native.GATES, native.DEGENERATE)
    histories = [
        held_matrices(excerpts, order, row)
        for order, row in zip(orders, sources, strict=True)
    ]
    instruments = [params(row[0]) for row in sources]
    extra = [params(anc[2]) for anc in handed.AUXILIARIES]
    lab = []
    for seed, receipt in zip(SEEDS, previous["stations"], strict=True):
        rng = np.random.default_rng(seed)
        read = [
            phase_panel(rng, ap, aux, words)
            for ap, aux, words in zip(instruments, extra, histories, strict=True)
        ]
        work = {}
        for name in ("prefix_8", "incident_2"):
            spectra = [
                [
                    population_endpoint_spectrum(ap, *hist[name][:2], state)
                    for state in (0, 1)
                ]
                for ap, hist in zip(instruments[:2], histories, strict=False)
            ]
            clocks = [item["independent_clock"] for item in read[:2]]
            work[name] = {
                label: work_lot(rng, ledger.routed_population(lot), spectra, clocks)
                for label, lot in receipt["four_lot_native_work"][
                    "cold_retained"
                ].items()
            }
        lab.append({"seed": seed, "field_candidate": read, "native_work_lots": work})
    return {
        "design_sha256": digest(HERE / "DESIGN.md"),
        "native_handed_field_sha256": digest(handed.RECEIPT),
        "native_lender_sha256": digest(native.RECEIPT),
        "starts_per_bank": SHOTS,
        "work_endpoint_order": [
            "before_loan",
            "after_loan",
            "after_hold",
            "after_refund",
        ],
        "stations": lab,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    if args.write and not args.archive:
        parser.error("--write requires the archived sphere")
    result = acquire(args.archive)
    payload = (
        json.dumps(result, separators=(",", ":"), allow_nan=False) + "\n"
    ).encode()
    if args.write:
        RECEIPT.write_bytes(gzip.compress(payload, mtime=0))
    elif gzip.decompress(RECEIPT.read_bytes()) != payload:
        raise SystemExit("Unbiased lender replay differs from the stored receipt")
    for lab in result["stations"]:
        for gate in lab["field_candidate"]:
            print(
                [
                    (name, gate["hold_banks"][name]["joined_signed_reads"])
                    for name in ("prefix_8", "incident_2")
                ]
            )
        print(
            "Signed work spectra",
            [
                x["held_and_terminal_energy"]
                for x in lab["native_work_lots"]["incident_2"]["11"].values()
            ][-1],
        )


if __name__ == "__main__":
    main()
