"""Two-source clock quadratures at every booked opportunity of the weak native word."""
import argparse
import gzip
import hashlib
import json
import math
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser.openwave.row_03.weighed_return.instrument import (
    loaded_source, mass, rest, source,
)

HERE = Path(__file__).resolve().parent
SEEDS = (725301, 725302)
SHOTS = 2**18
LIFTS = {"native": (0, 0), "one_warm": (1, 0), "pair_warm": (0, 1), "every_booking_pair": (0, 84)}
WARM = np.array([1, 1, 0])


def prefix_turns(tape, port, sector, contrast):
    frames = [np.eye(3)]
    for a, b, edge, sign in tape:
        active = port in (a, b) and sign < 0
        step = rest.turn(edge, contrast, sector) if active else np.eye(3)
        frames.append(step @ frames[-1])
    return frames


def paired_law(vector, frame, turn, tick, period, lift, quadrature):
    # Cold/axial hand at A, ordinary three-way level read at B.
    alpha = frame.conj().T @ vector
    onsite, connected = lift
    charge = onsite * (WARM[:, None] + WARM) + connected * np.outer(WARM, WARM)
    phases = np.exp((-2j * np.pi * tick / period) * charge)
    transported = turn @ frame
    amplitudes = transported @ (np.outer(alpha, alpha) * phases) @ transported.T
    axial, up, cold = transported.T
    hands = np.column_stack(((cold + quadrature*axial)/np.sqrt(2),
                             (cold - quadrature*axial)/np.sqrt(2), up))
    result = abs(hands.conj().T @ amplitudes @ transported.conj()) ** 2
    if abs(result.sum()-1) > 1e-11:
        raise ArithmeticError("incomplete terminal two-source measurement")
    result = result.round(13)
    return result / result.sum()


def joint_hands(counts):
    # Array axes are appointment, X/Y, A outcome, B level. No postselected denominator.
    signed = (counts[:, :, 0, :] - counts[:, :, 1, :]) / SHOTS
    joint = signed[:, 0, :] + 1j * signed[:, 1, :]
    return {"cold": joint[:, 2], "warm": joint[:, :2].sum(axis=1)}


def run():
    ex, optical, _, _ = loaded_source()
    tape = rest.sphere.steps(ex)
    period = len(tape)
    if period != 84:
        raise ValueError("source word changed")
    means = len(SEEDS) * len(mass.PORTS) * len(LIFTS) * (period + 1) * 2 * 2
    radius = math.sqrt(2) * math.sqrt(2*math.log(2*means/.01) / SHOTS)
    labs, banks = [], []
    for seed in SEEDS:
        rng = np.random.default_rng(seed)
        ports, records = {}, {}
        for port in mass.PORTS:
            word, raw, frame, _, _ = source(ex, port, optical["contrast"])
            sector = rest.sphere.first_word(ex)[port]
            turns = prefix_turns(tape, port, sector, optical["contrast"])
            np.testing.assert_allclose(turns[-1], word, atol=2e-12, rtol=0)
            readings, bank = {}, {}
            for name, lift in LIFTS.items():
                counts = np.array([[rng.multinomial(SHOTS,
                    paired_law(raw, frame, u, k, period, lift, q).ravel()).reshape(3, 3)
                    for q in (1, 1j)] for k, u in enumerate(turns)])
                bank[name] = counts.tolist()
                record = {}
                for label, values in joint_hands(counts).items():
                    spectrum = abs(np.fft.ifft(values[:period]))
                    best = int(spectrum.argmax())
                    next_value = float(np.max(np.delete(spectrum, best)))
                    record[label] = {"winning_harmonic": best,
                                     "amplitude": round(float(spectrum[best]), 10),
                                     "largest_other": round(next_value, 10),
                                     "resolved": bool(spectrum[best] - next_value > 2*radius),
                                     "full_word_minus_launch": round(float(abs(values[-1]-values[0])), 10)}
                readings[name] = record
            ports[str(port)], records[str(port)] = readings, bank
        labs.append(ports)
        banks.append(records)
    packed = (json.dumps({"source_ports": list(mass.PORTS), "seeds": SEEDS, "labs": banks,
              "axes": ["booking stop 0..84", "X or Y", "A plus/minus/upper", "B axial/upper/cold"]},
              separators=(",", ":"), sort_keys=True) + "\n").encode()
    return {"schema": "mv.standing.paired.subword.v1", "word_opportunities": period,
            "seeds": SEEDS, "shots_per_joint_bank": SHOTS, "family_signed_means": means,
            "simultaneous_99_modulus_radius": radius, "source_sha256": optical["cell_excerpt_sha256"],
            "counts_uncompressed_sha256": hashlib.sha256(packed).hexdigest(), "labs": labs}, packed


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    summary, raw = run()
    data = json.dumps(summary, indent=1, allow_nan=False) + "\n"
    target, banks = HERE/"results.json", HERE/"counts.json.gz"
    if args.write:
        target.write_text(data)
        banks.write_bytes(gzip.compress(raw, mtime=0))
    elif data != target.read_text() or raw != gzip.decompress(banks.read_bytes()):
        raise SystemExit("One or more subword banks differ.")
    print("Verified every two-source clock stop, both quadratures, both laboratories and all four phase laws.")

