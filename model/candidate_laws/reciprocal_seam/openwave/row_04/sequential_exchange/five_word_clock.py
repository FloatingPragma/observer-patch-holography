"""Read signed phase on the Row 3 packet's single-observer, five-word charged source."""

import argparse
import hashlib
import json
import math
from pathlib import Path
import sys

import numpy as np
from scipy.linalg import expm


MANIFEST = "fe71146af170e88e5cfe2ea0a838c857d59dfcd7afe41da93207f00809432978"
RECEIPT = Path(__file__).with_name("five-word-clock.json")
SIGNS = ("even", "odd")  # X+, X- on the two original stock orders


def close(actual, expected):
    np.testing.assert_allclose(actual, expected, rtol=0, atol=3e-11)


def load_packet(root):
    manifest = (root / "MANIFEST.sha256.json").read_bytes()
    if hashlib.sha256(manifest).hexdigest() != MANIFEST:
        raise ValueError("Unexpected Row 3 packet manifest")
    hashes = json.loads(manifest)["files"]
    for name, digest in hashes.items():
        if hashlib.sha256((root / name).read_bytes()).hexdigest() != digest:
            raise ValueError(f"Row 3 packet hash mismatch for {name}")
    sys.dont_write_bytecode = True
    sys.path[:0] = [str(root / "proper_clock"), str(root / "action_loop")]
    import echo
    import instrument_compiler as compiler
    return echo, compiler


def native_births(fixture):
    """Keep the two separate collar outcomes and their actual electric words."""
    births = {}
    for row in fixture["receipt"]["birth"]:
        term = row["term"]
        flag = (term["coin"], term["collar"])
        basis = fixture["words"].index(row["after"])
        if basis > 1:
            raise ValueError("Native birth left the source")
        births.setdefault(flag, np.zeros(2))[basis] += term["amplitudeHalves"] / 2
    if set(births) != {(0, 2), (1, 2)}:
        raise ValueError("Unexpected native collar records")
    for v in births.values():
        close(v @ v, 0.5)
    return {flag: np.outer(v, v) / (v @ v) for flag, v in births.items()}


def signed_readers(compiler, on, held):
    orders = [np.diag([1, 0]), np.diag([0, 1])]
    readers = {}
    for axis in ("X", "Y"):
        program = compiler.source_program(axis, on)
        reverse = compiler.inverse_program(program, on, held)
        rotation = compiler.unitary(program, on, held)
        restore = compiler.unitary(reverse, on, held)
        for kind, duration in [*program, *reverse]:
            if kind not in ("on", "held") or duration < 0:
                raise ValueError("Signed comparison needs an unavailable exposure")
        readers[axis] = [restore @ p @ rotation for p in orders]
        for k, sign in zip(readers[axis], (1, -1), strict=True):
            expected = (np.eye(2) + sign * getattr(compiler, axis)) / 2
            # Only a common phase from the positive-time inverse may remain.
            close(k, np.trace(k) * expected)
            close(k.conj().T @ k, expected)
    return orders, readers


def weights(operators, rho):
    return np.array([np.trace(k @ rho @ k.conj().T).real for k in operators])


def free_birth(on, birth, readers):
    omega = (np.linalg.eigvalsh(on)[1] - np.linalg.eigvalsh(on)[0]).real
    close(omega, math.sqrt(13) / 2)
    observations = []
    for t in (0, 0.5, 1, 2, 3):
        flight = expm(-1j * t * on)
        rho = flight @ birth @ flight.conj().T
        odd, minus_y = [weights(readers[a], rho)[1] for a in ("X", "Y")]
        close([odd, minus_y], [1 - 9 / 13 * math.sin(omega * t / 2)**2,
                               (1 + 3 / math.sqrt(13) * math.sin(omega * t)) / 2])
        observations.append([t, round(odd, 10), round(minus_y, 10)])
    return observations


def replay(root):
    echo, compiler = load_packet(root)
    fixture = echo.bind()
    flags = echo.flag_certificate(fixture)
    on, held = fixture["Hs"][:2, :2], fixture["D"][:2, :2]
    close(held[0, 0] - held[1, 1], 1.5)
    close(fixture["Hs"][2:, :2], 0)
    orders, readers = signed_readers(compiler, on, held)
    flip_program = echo.compile_unitary(echo.Y, on, held)
    flight = expm(-32j * fixture["H"])
    transfer = flight[np.ix_([4, 3], [0, 1])]
    success = abs(np.linalg.det(transfer))**2
    readings = {}
    birth_banks = native_births(fixture)
    direct = free_birth(on, next(iter(birth_banks.values())), readers)
    for birth in birth_banks.values():
        close(free_birth(on, birth, readers), direct)
        close(weights(orders, birth), [0.5, 0.5])
        for order in orders:
            prepared = 2 * order @ birth @ order
            close(weights(readers["X"], prepared), [0.5, 0.5])
            for index, k in enumerate(readers["X"]):
                branch = 2 * k @ prepared @ k.conj().T
                cycle = echo.run_cycle(fixture, branch, 32, 32, flip_program)
                first_fail = cycle["first_no_probability"]
                second_fail = cycle["second_no_probability"]
                returned = cycle["returned_clock"]
                close(cycle["both_yes_probability"], success)
                close(returned, success * branch)
                terminal = {}
                for label, t, angle in (("plus_pi_3", 2 * math.pi / 9, math.pi / 3),
                                        ("minus_pi_3", 10 * math.pi / 9, -math.pi / 3)):
                    advance = expm(-1j * t * held)
                    rotated = advance @ returned @ advance.conj().T
                    for axis, phase in (("X", math.cos(angle)), ("Y", math.sin(angle))):
                        pair = weights(readers[axis], rotated)
                        close(pair[index], success * (1 + phase) / 2)
                        close(first_fail + second_fail + sum(pair), 1)
                        terminal[f"{label}/{axis}"] = [round(float(p), 10) for p in pair]
                data = {"first_leg_fail": round(first_fail, 10),
                        "second_leg_fail": round(second_fail, 10),
                        "two_flags_and_terminal_plus_minus": terminal}
                if readings.setdefault(SIGNS[index], data) != data:
                    raise ValueError("Conditional outcomes changed across input order or collar")
    return {
        "packet_manifest_sha256": MANIFEST, "oph_pin": fixture["pin"],
        "source": "Five-word charged source at ports 0 and 1 within one twelve-port observer.",
        "field_flag_edges_receiver_then_source": [flags["receiver_boundary_seam"], flags["source_boundary_seam"]],
        "formation_without_launch_read": {
            "columns": ["source-only generator exposure", "P(X-)", "P(Y-)"],
            "observations": direct, "gap_per_exposure": "sqrt(13)/2",
            "forecast_odd": "1 - (9/13) sin(Omega*t/2)^2",
            "forecast_minus_y": "(1 + (3/sqrt(13)) sin(Omega*t))/2"},
        "selective_echo": {
            "probability_each_collar": 0.5, "probability_each_initial_order_given_collar": 0.5,
            "probability_each_first_X_given_order": 0.5,
            "branch_law": "Given any birth collar, either initial order and the listed first X reading. "
                          "Add the two failed-flag probabilities and both terminal signs for each setting.",
            "equal_positive_flight_exposures": [32, 32], "both_flags": round(float(success), 10),
            "held_field_gap_per_exposure": "3/2", "held_exposures_plus_minus": ["2*pi/9", "10*pi/9"],
            "readings": readings},
        "scope": "Finite model probabilities on the supplied isolated aperture. Positive on/held bookings "
                 "and the coherent sharp-field recording operation are apparatus inputs. "
                 "Each sharp source order identifies one complete word on the two-word code. "
                 "The two echo flags coarsen the five-word space. Proper time and the physical vacuum-relative "
                 "rest energy require further identifications."}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--packet", type=Path, required=True)
    parser.add_argument("--record", action="store_true", help="Print the deterministic receipt")
    args = parser.parse_args()
    result = replay(args.packet.resolve())
    if args.record:
        print(json.dumps(result, indent=2))
    elif result != json.loads(RECEIPT.read_text()):
        raise ValueError("Five-word clock receipt changed")
    else:
        print("Verified both birth collars, both sharp orders, both parity outcomes and all echo flags.")


if __name__ == "__main__":
    main()
