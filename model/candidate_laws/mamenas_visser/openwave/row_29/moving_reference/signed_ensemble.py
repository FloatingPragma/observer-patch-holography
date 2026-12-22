"""Compare circular marks after repeated compatible native SWAP signs."""

import argparse
from functools import cache
import gzip
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from model.experiments.mamenas_visser_formation import dynamic_slice as sim
from model.experiments.mamenas_visser_formation.reference import operators

from . import measure as fixed


SEEDS = (2026113073, 2026113121)


def compatible_word(addresses, ground, modes):
    size = len(addresses)
    word = []
    for parity in (1, 0):
        for a in range(parity, size, 2):
            b = (a + 1) % size
            p, q = addresses[a][1], addresses[b][1]
            turn = sum(operators(p, q, 1))[:3, :3]
            displacement = np.linalg.norm(turn @ ground - ground)
            if displacement < 2e-14:
                phases = np.array([np.vdot(mode, turn @ mode) for mode in modes])
                np.testing.assert_allclose(abs(phases), 1, atol=2e-14, rtol=0)
                for phase, mode in zip(phases, modes, strict=True):
                    np.testing.assert_allclose(
                        turn @ mode, phase * mode, atol=2e-14, rtol=0
                    )
                word.append((a, b, complex(phases[0] * phases[1].conj())))
            else:
                if displacement < 1e-9:
                    raise ArithmeticError("Unresolved ground closure for a native turn")
                word.append((a, b, None))
    return word


def book(matrices, a, b, phase):
    # The three matrices are the two rail populations and their retained cross term.
    block = (
        matrices[:, a, a] + matrices[:, b, b] - matrices[:, a, b] - matrices[:, b, a]
    ) / 4
    row = (matrices[:, a, :] + matrices[:, b, :]) / 2
    matrices[:, a, :] = matrices[:, b, :] = row
    col = (matrices[:, :, a] + matrices[:, :, b]) / 2
    matrices[:, :, a] = matrices[:, :, b] = col
    if phase is not None:
        block[2] *= phase
        matrices[:, a, a] += block
        matrices[:, b, b] += block
        matrices[:, a, b] -= block
        matrices[:, b, a] -= block


@cache
def check_book():
    # Independently construct both pair projectors in the excitation chart.
    rng = np.random.default_rng(20291130)
    original = rng.normal(size=(3, 4, 4)) + 1j * rng.normal(size=(3, 4, 4))
    identity = np.eye(4)
    swap = identity[[3, 1, 2, 0]]
    plus, minus = (identity + swap) / 2, (identity - swap) / 2
    for phase in (None, 1, np.exp(0.72j)):
        computed = original.copy()
        book(computed, 0, 3, phase)
        exact = plus @ original @ plus
        if phase is not None:
            exact += (minus @ original @ minus) * np.array([1, 1, phase])[:, None, None]
        np.testing.assert_allclose(computed, exact, atol=2e-14, rtol=0)


def traced_cohort(matrices):
    return float(np.trace(matrices[:2], axis1=1, axis2=2).real.mean())


def reduce_word(source, pivot, end, word, handedness, parked, *, stops=fixed.STOPS):
    reference = np.zeros_like(source)
    reference[(pivot - 1) % len(reference)], reference[pivot] = 2**-0.5, 2**-0.5
    quiet = np.array(
        [
            np.outer(source, source.conj()),
            np.outer(reference, reference.conj()),
            np.outer(source, reference.conj()),
        ]
    )
    all_signs = quiet.copy()
    before, losses, reads = 1.0, [], {}
    for step in range(1, max(stops) + 1):
        for a, b, phase in word:
            if phase is not None:
                phase = 1 if parked else phase if handedness > 0 else phase.conjugate()
            book(all_signs, a, b, phase)
            book(quiet, a, b, None)
        total = traced_cohort(all_signs)
        losses.append(before - total)
        before = total
        if step in stops:
            active = all_signs - quiet
            terminal_a, terminal_b, cross = active[:, end, end]
            accepted = (terminal_a.real + terminal_b.real) / 4
            unmarked = traced_cohort(quiet)
            other = total - unmarked - accepted
            if abs(cross) ** 2 > terminal_a.real * terminal_b.real + 2e-14:
                raise ArithmeticError("Nonpositive retained terminal block")
            reads[step] = (accepted, complex(cross) / 2, other, unmarked, tuple(losses))
    return reads


def detector(station, reads, control=None):
    stops = {}
    for step, (accepted, cross, other, unmarked, losses) in reads.items():
        if control == "copy":
            cross = 0
        elif control == "phase":
            cross *= np.exp(1j * fixed.CLOCK_CONTROL * (step - fixed.STOPS[0]))
        banks = []
        for offset in (cross.real, cross.imag):
            banks.append(
                station.draw(
                    [
                        (accepted + offset) / 2,
                        (accepted - offset) / 2,
                        other,
                        unmarked,
                        *losses,
                    ]
                )
            )
        exact = cross / accepted
        measured, radius = fixed.read_complex(banks)
        if abs(measured - exact) > radius:
            raise ArithmeticError(
                "Ensemble Ramsey sampler does not resolve the joint law"
            )
        stops[str(step)] = banks
    return {"stops": stops, "phase_slopes_99": fixed.phases_between(stops)}


def run(protocol, cycles, witness):
    check_book()
    fixed_result = json.loads(gzip.decompress(witness.read_bytes()))
    observed = {int(a): row for a, row in fixed_result["formation_words"].items()}
    cfg = sim.read_protocol(protocol)
    geometry = sim.certified_gateways(cfg, 202)
    stations = tuple(fixed.Station(seed) for seed in SEEDS)
    loops = []
    for path in cycles:
        addresses = fixed.validate_loop(cfg, geometry, fixed.cycle_from_file(path))
        if any(observed[a][0] & (1 << p) for a, p in addresses):
            raise ValueError(
                "The signed ensemble requires observed first-sector words along the whole loop"
            )
        a, b, end = fixed.pivot_and_receiver(addresses)
        ground, (x, y), _ = fixed.native_axes(addresses, a, b)
        modes = ((x + 1j * y) / np.sqrt(2), (x - 1j * y) / np.sqrt(2))
        word = compatible_word(addresses, ground, modes)
        labs = []
        for station in stations:
            banks = []
            for winding in fixed.WINDINGS:
                source = fixed.winding_mode(len(addresses), a, winding)
                for handedness in (1, -1):
                    native = reduce_word(source, a, end, word, handedness, False)
                    parked = reduce_word(source, a, end, word, handedness, True)
                    for t in fixed.STOPS:
                        np.testing.assert_allclose(
                            native[t][0], parked[t][0], atol=2e-14, rtol=0
                        )
                        np.testing.assert_allclose(
                            native[t][2:4], parked[t][2:4], atol=2e-14, rtol=0
                        )
                    read = {
                        "winding": winding,
                        "circular_sign": handedness,
                        "spatial_counts": fixed.spatial(station, source),
                        "native": detector(station, native),
                        "parked": detector(station, parked),
                    }
                    if winding == 1 and handedness == 1:
                        read["copied"] = detector(station, native, "copy")
                        read["planted_phase"] = detector(station, native, "phase")
                    banks.append(read)
            labs.append(banks)
        loops.append(
            {
                "addresses": [[str(owner), port] for owner, port in addresses],
                "collector": end,
                "admissible_negative": [
                    [u, v, phase.real, phase.imag]
                    for u, v, phase in word
                    if phase is not None
                ],
                "stations": labs,
            }
        )
    assert sum(station.banks for station in stations) < 2**15
    return {
        "trials_per_bank": fixed.SHOTS,
        "seeds": SEEDS,
        "clock_stops": fixed.STOPS,
        "protocol_sha256": sha256(protocol.read_bytes()).hexdigest(),
        "design_sha256": sha256(
            (fixed.HERE / "SIGNED_DESIGN.md").read_bytes()
        ).hexdigest(),
        "witness_receipt_sha256": sha256(witness.read_bytes()).hexdigest(),
        "loops": loops,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("protocol", type=Path)
    parser.add_argument("--cycle-file", type=Path, action="append", required=True)
    parser.add_argument(
        "--witness", type=Path, default=fixed.HERE / "full_archive.json.gz"
    )
    parser.add_argument(
        "--receipt", type=Path, default=fixed.HERE / "signed_records.json.gz"
    )
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = run(args.protocol, args.cycle_file, args.witness)
    payload = (
        json.dumps(result, separators=(",", ":"), allow_nan=False) + "\n"
    ).encode()
    if args.write:
        with args.receipt.open("xb") as stream:
            stream.write(gzip.compress(payload, mtime=0))
    elif gzip.decompress(args.receipt.read_bytes()) != payload:
        raise ValueError("Repeated signed-ensemble records differ")
    print(
        [
            (len(row["addresses"]), len(row["admissible_negative"]))
            for row in result["loops"]
        ]
    )


if __name__ == "__main__":
    main()
