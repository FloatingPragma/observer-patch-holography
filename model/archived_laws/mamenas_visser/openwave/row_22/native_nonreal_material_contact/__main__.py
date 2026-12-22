"""Join the actual emitted neutral line to the four-work signed contact."""

import argparse
import gzip
from itertools import product
import json
from pathlib import Path

import numpy as np

from ...observer_atlas.smart_batch.records import counts, digest, radius
from ...row_09.current_attachment import __main__ as source
from ..material_native_centre import __main__ as contact

HERE = Path(__file__).resolve().parent
OUT = HERE / "records.json.gz"
LINK, ECHO, RANGE, HOLD = contact.LINK, contact.ECHO, contact.RANGE, contact.HOLD
STARTS = 2**60
SEEDS = (230113, 230117)
SIGNS = (1, -1)
WORDS = tuple(product(SIGNS, repeat=2))
OUTCOMES = tuple(product((False, True), repeat=3))
ARMS = {
    "marked_upper": (1, 1, "cartesian", False, False),
    "marked_conjugate": (1, -1, "cartesian", False, False),
    "marked_orthogonal": (1, 1, "orthogonal", False, False),
    "clear_upper": (0, 1, "cartesian", False, False),
    "clear_conjugate": (0, -1, "cartesian", False, False),
    "clear_reverse_order": (0, 1, "cartesian", True, False),
    "clear_orthogonal": (0, 1, "orthogonal", False, False),
    "clear_cut": (0, 1, "cartesian", False, True),
}


def calibration():
    refs, _ = source.references()
    frame = refs[0][0]
    _, _, actual, port_chart = source.actual_source("emitted")
    emitted = {}
    for orientation, basis in ((1, frame), (-1, frame.conjugate())):
        donor, host = basis[:, 2], basis[:, 1]
        projectors = [source.projector(basis[:, k]) for k in range(3)] + [
            source.law.SECTORS[1]
        ]
        delivered = source.projector(np.kron(donor, host))
        table = np.zeros((2, 4, 4))
        for i, ops in enumerate(source.branches()):
            for op in ops:
                np.testing.assert_allclose(op.imag, 0, atol=ECHO.TOL)
            outgoing = source.law.channel(ops, delivered)
            for a, b in product(range(4), repeat=2):
                table[i, a, b] = source.law.probability(
                    outgoing, np.kron(projectors[a], projectors[b])
                )
        np.testing.assert_allclose(table, port_chart, atol=ECHO.TOL)
        np.testing.assert_allclose(table[:, 1, 2].sum(), 0.5, atol=ECHO.TOL)
        np.testing.assert_allclose(
            source.projector(donor),
            actual if orientation == 1 else actual.conjugate(),
            atol=ECHO.TOL,
        )
        emitted[orientation] = (donor, table)
    np.testing.assert_allclose(np.vdot(emitted[1][0], emitted[-1][0]), 0, atol=ECHO.TOL)
    return frame[:, 1], emitted


def transported(pulse, source_table, gate):
    marker = np.eye(6)[3]
    launch = np.outer(pulse, marker)
    probabilities, labels, accepted = [], [], []
    for emission_sign, cooled, received in np.ndindex(source_table.shape):
        weight = source_table[emission_sign, cooled, received]
        if (cooled, received) != (1, 2):
            labels.append([emission_sign, cooled, received, None, None])
            probabilities.append(weight)
            continue
        for signed in SIGNS:
            after = LINK.booking(launch, (0, 1), signed, gate)
            for moved in (False, True):
                detected = np.zeros((6, 6), complex)
                if moved:
                    detected[3:, :3] = after[3:, :3]
                    np.testing.assert_allclose(
                        detected, signed * launch.T / 2, atol=ECHO.TOL
                    )
                    accepted.append(len(probabilities))
                else:
                    detected[:3, 3:] = after[:3, 3:]
                    np.testing.assert_allclose(detected, launch / 2, atol=ECHO.TOL)
                labels.append([emission_sign, cooled, received, signed, moved])
                probabilities.append(weight * float(np.linalg.norm(detected) ** 2))
    np.testing.assert_allclose(sum(probabilities), 1, atol=ECHO.TOL)
    np.testing.assert_allclose(
        sum(probabilities[k] for k in accepted), 0.25, atol=ECHO.TOL
    )
    return probabilities, labels, accepted


def half(phase, modes, flags):
    wave = phase
    for axis, (orbital, yes) in enumerate(zip(modes, flags, strict=True)):
        proj = np.outer(orbital, orbital.conj())
        if not yes:
            proj = np.eye(6) - proj
        wave = np.moveaxis(np.tensordot(proj, wave, axes=(1, axis)), 0, axis)
    return wave


def laws(dial, probe, gate, standard, role, reverse, cut):
    native = np.zeros((2, 4, 8, 6, 6, 6), complex)
    home = np.zeros_like(native)
    overlap = []
    for limb, initial in enumerate(ECHO.INPUTS):
        rung = initial[0]
        data = np.zeros(6, complex)
        data[3 * role : 3 * (role + 1)] = dial[:, rung]
        inputs = (data, standard, probe)
        start = np.einsum("i,j,k->ijk", *inputs) / np.sqrt(2)
        calc = []
        for k, (s, t) in enumerate(WORDS):
            word = [((0, 1), s), ((0, 2), t)]
            if reverse:
                word.reverse()
            wave = start
            for pair, sign in word:
                wave = (
                    wave / np.sqrt(2)
                    if cut and pair == (0, 1)
                    else LINK.booking(wave, pair, sign, gate)
                )
            expected = (
                1
                + s * abs(np.vdot(data, standard)) ** 2
                + t * abs(np.vdot(data, probe)) ** 2
            )
            triple = (
                np.vdot(data, standard)
                * np.vdot(standard, probe)
                * np.vdot(probe, data)
            )
            if not cut:
                expected = (
                    expected + s * t * (triple if reverse else triple.conjugate())
                ) / 4
            else:
                expected = (1 + t * abs(np.vdot(data, probe)) ** 2) / (2 * np.sqrt(2))
            amplitude = np.vdot(start, wave) * 2
            np.testing.assert_allclose(amplitude, expected, atol=ECHO.TOL)
            calc.append([float(amplitude.real), float(amplitude.imag)])
            for i, flags in enumerate(OUTCOMES):
                native[limb, k, i] = half(wave, inputs, flags)
                home[limb, k, i] = half(start / 2, inputs, flags)
        overlap.append(calc)
    out = {}
    for name, (a, b) in {
        "native": (native, home),
        "route_parked": (native, native),
        "route_positive": (composition_phase(1) * native, native),
        "route_negative": (composition_phase(-1) * native, native),
    }.items():
        law = np.array(
            [
                [
                    (abs(b + sign * q * a) ** 2).sum(axis=(-1, -2, -3)) / 4
                    for sign in SIGNS
                ]
                for q in ECHO.ANALYZERS
            ]
        )
        np.testing.assert_allclose(law.reshape(4, -1).sum(axis=1), 1, atol=ECHO.TOL)
        if name.startswith("route"):
            np.testing.assert_allclose(
                law.sum(axis=1),
                np.broadcast_to(
                    (abs(native) ** 2).sum(axis=(-1, -2, -3)), law.sum(axis=1).shape
                ),
                atol=ECHO.TOL,
            )
        out[name] = law
    return out, overlap


def composition_phase(orientation):
    return contact.composition.cyclic_address_phase(orientation)


def draw(rng, enrollment, prior, p_source, ready, detector):
    fills = [counts(rng, enrollment, STARTS) for _ in range(2)]
    found = [int(f[5:].sum()) for f in fills]
    joined = min(found)
    selected = int(rng.binomial(joined, 0.5))
    meters = counts(rng, prior, selected)
    emission = counts(rng, p_source, int(meters[-1]))
    finals = []
    for branch in ready:
        n = int(emission[branch])
        tally = np.array([counts(rng, p, n) for p in detector])
        np.testing.assert_allclose(tally / n, detector, atol=radius(n), rtol=0)
        finals.append(tally.tolist())
    return {
        "fills": [f.tolist() for f in fills],
        "unused": [n - joined for n in found],
        "preparation_refusals": joined - selected,
        "held_debits": meters.tolist(),
        "emission_delivery_counts": emission.tolist(),
        "contact_by_delivery_category": finals,
    }


def run():
    settings_source, settings, frames, _, _ = LINK.route.booking_records()
    dial, gap, gateway, meter, prep = LINK.clock_and_bookings(settings_source, settings)
    _, _, admit = LINK.enrolled_link(prep)
    pair = LINK.booking(
        np.outer(LINK.I3[0], LINK.I3[1]), (0, 1), -1, prep[-1]
    ) / np.sqrt(admit)
    ECHO.WORK.transport.verify_herald(pair[..., None], gateway, meter)
    _, home, near, far, begin, slot = RANGE.enrolled_graph(settings_source)
    RANGE.certify_move((near[1], far[1]))
    archive = LINK.route.archive.RECEIPT
    owners = {
        int(x["owner"]): x
        for x in json.loads(gzip.decompress(archive.read_bytes()))["excerpts"]
    }
    gate_mask = bytes.fromhex(owners[near[0]]["banks_hex"])[33 * (begin - 1) + slot]
    edge = LINK.route.archive.law.LABELLING[slot]
    assert gate_mask == 0 and set(edge) == {near[1], far[1]}
    gate = LINK.face.sim.rotation(*edge, gate_mask.bit_count())
    np.testing.assert_allclose(gate, np.eye(6), atol=ECHO.TOL)
    axial, probes = calibration()
    ref = eigen_standards(dial, axial)
    transports = {ori: transported(*p, gate) for ori, p in probes.items()}
    home_word = ECHO.all_words(owners[home[0]], home[1], dial, begin)[contact.WAIT]
    reports = {}
    for route, site in enumerate((near, far)):
        here = ECHO.all_words(owners[site[0]], site[1], dial, begin)[contact.WAIT]
        prior = contact.thermal_hold((here[0], home_word[0]))
        enroll = HOLD.prefix(
            settings_source,
            settings,
            frames,
            dial,
            1 if route == 0 else 1 - 0.5**RANGE.CAP,
        )
        modes = {}
        for h, (name, (role, ori, key, reverse, cut)) in enumerate(ARMS.items()):
            p, labels, ready = transports[ori]
            banks, forecast = laws(
                dial, probes[ori][0], gate, ref[role, key], role, reverse, cut
            )
            modes[name] = {
                "delivery_categories": labels,
                "admitted_indices": ready,
                "contact_forecast": forecast,
                "stations": [
                    {
                        arm: draw(rng, enroll, prior, p, ready, law)
                        for arm, law in banks.items()
                    }
                    for rng in (
                        np.random.default_rng([seed, route, h]) for seed in SEEDS
                    )
                ],
            }
        reports[str(route + 2)] = {
            "held_word_hashes": [here[2], home_word[2]],
            "arms": modes,
        }
    return {
        "protocol_sha256": digest(HERE / "DESIGN.md"),
        "archive_sha256": digest(archive),
        "emitter_receipt_sha256": digest(source.HERE / "results.json"),
        "independent_probe_reads": probe_reads(probes, axial, gap),
        "previous_material_contact_sha256": digest(contact.OUT),
        "starts_per_fill": STARTS,
        "seeds": SEEDS,
        "held_sweeps": contact.WAIT,
        "held_initial_words": ECHO.INPUTS.tolist(),
        "held_terminal_words": ECHO.RUNGS.tolist(),
        "rung_gap": gap,
        "zero_turn_appointment": [begin, slot, list(edge), gate_mask],
        "axes": [
            "quadrature",
            "lamp",
            "logical limb",
            "contact signs",
            "terminal return bits",
        ],
        "signs": WORDS,
        "return_bits": OUTCOMES,
        "placements": reports,
    }


def eigen_standards(dial, axial):
    return {
        (0, "cartesian"): np.eye(6)[0],
        (1, "cartesian"): np.eye(6)[3],
        (0, "orthogonal"): axial,
        (1, "orthogonal"): np.r_[np.zeros(3), dial[:, 2]],
    }


def probe_reads(probes, axial, gap):
    output_order = (probes[1][0], probes[-1][0], axial)
    registers = {}
    for orientation, (p, _) in probes.items():
        labels = abs(np.array([np.vdot(q, p) for q in output_order])) ** 2
        for seed in SEEDS:
            rng = np.random.default_rng([seed, 7, orientation + 1])
            registers[f"{orientation}/{seed}"] = {
                "counts_upper_lower_axial": counts(rng, labels, 2**22).tolist(),
                "four_work_clock_calibrations": [
                    LINK.reset.clock(rng, gap) for _ in range(4)
                ],
            }
    return registers


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    payload = (
        json.dumps(run(), separators=(",", ":"), allow_nan=False) + "\n"
    ).encode()
    if args.write:
        OUT.write_bytes(gzip.compress(payload, compresslevel=9, mtime=0))
    elif gzip.decompress(OUT.read_bytes()) != payload:
        raise SystemExit("Nonreal material contact differs from its saved receipt")
    print(
        "Verified the separately emitted probe, marked restriction and orientation controls."
    )


if __name__ == "__main__":
    main()
