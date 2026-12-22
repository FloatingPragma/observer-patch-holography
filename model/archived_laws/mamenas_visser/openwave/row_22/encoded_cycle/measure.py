"""Trace-pair calibration and same-source reference counts for booked face words."""

import argparse
from fractions import Fraction
import gzip
from itertools import product
import json
from pathlib import Path

import numpy as np

from ...observer_atlas.smart_batch.records import counts, digest
from ..closed_route import measure as closed
from ..source_orientation.measure import arrivals
from ..transported_phase import archive
from ..transported_phase import measure as transport

HERE = Path(__file__).resolve().parent
RECEIPT = HERE / "records.json.gz"
SEEDS = (302321, 302323)
ROOT_ANGLES = sorted(
    {
        Fraction(2 * j, 3 * k)
        for k in range(1, 5)
        for j in range(1, 1 + (3 * k) // 2)
        if j % 3
    }
)
SWAP3 = np.eye(9).reshape(3, 3, 9).transpose(1, 0, 2).reshape(9, 9)
PAIR = np.eye(3).reshape(9) / np.sqrt(3)
IDENTITY = np.eye(3)


def branch_audit(labels):
    """Check the complete move operator, allowing a spectator by linearity."""
    source = transport.EFFECTS[transport.TAGS.index((1, 0))]
    target = transport.EFFECTS[transport.ARRIVAL]
    for edge in labels:
        for sign in (1, -1):
            pulse = sum(closed.operators(*edge, int(sign < 0)))
            pair = np.kron(pulse, pulse)
            selected = (
                target @ pair @ (transport.I + sign * transport.SWAP) @ source / 2
            )
            wrapped = (sign / 2) * pair @ transport.SWAP @ source
            np.testing.assert_allclose(selected, wrapped, atol=2e-13, rtol=0)
            np.testing.assert_allclose(
                selected.conj().T @ selected, source / 4, atol=2e-13, rtol=0
            )


def follow(labels, signs):
    gate = IDENTITY
    for edge, sign in zip(labels, signs, strict=True):
        gate = closed.turn(edge, sign) @ gate
    np.testing.assert_allclose(gate.imag, 0, atol=2e-13)
    np.testing.assert_allclose(gate.real.T @ gate.real, IDENTITY, atol=2e-13)
    np.testing.assert_allclose(np.linalg.det(gate.real), 1, atol=2e-13)
    return gate.real


def ledger(rng, signs, positive):
    offered = 2 ** (29 + 2 * len(signs))
    survival = 1.0
    records = []
    for sign in signs:
        # In order (+ or -, then 00, 01, 10, 11). The chosen move continues.
        cause = np.tile([0, 0.25, 0.25, 0], 2)
        cause[4 * (sign < 0) + transport.ARRIVAL] = 0
        records.extend(survival * cause)
        survival /= 4
    assert -2e-13 <= positive <= 1 + 2e-13
    records.extend((survival * positive, survival * (1 - positive)))
    return counts(rng, records, offered).tolist()


def trace_read(left, right):
    returned = np.kron(left, right) @ PAIR
    return float(abs(PAIR @ returned) ** 2)


def compare_material(source, left, right):
    a = left @ source @ left.T
    b = right @ source @ right.T
    probability = np.trace((np.eye(9) + SWAP3) @ np.kron(a, b)).real / 2
    np.testing.assert_allclose(probability, (1 + np.trace(a @ b).real) / 2, atol=2e-13)
    return float(probability)


def controls(rng):
    data = {"parked": ledger(rng, (), trace_read(IDENTITY, IDENTITY))}
    for angle in ROOT_ANGLES:
        radians = float(angle) * np.pi
        c, s = np.cos(radians), np.sin(radians)
        cue = np.array([[c, -s, 0], [s, c, 0], [0, 0, 1]])
        data[str(angle)] = ledger(rng, (), trace_read(cue, IDENTITY))
    return data


def compare_word(rng, route, signs, stocks):
    labels = [closed.booked_edge(a, b, "native") for a, b in zip(route, route[1:])]
    return_labels = [
        closed.booked_edge(a, b, "inverse") for a, b in zip(route[::-1], route[-2::-1])
    ]
    branch_audit(set(labels + return_labels))
    forward = follow(labels, signs)
    inverse = follow(return_labels, signs[::-1])
    np.testing.assert_allclose(inverse @ forward, IDENTITY, atol=2e-13, rtol=0)
    maps = {
        "split": (signs, forward, IDENTITY),
        "together": (signs + signs, forward, forward),
        "undo": (signs + signs[::-1], inverse @ forward, IDENTITY),
    }
    trace_banks = {}
    source_banks = {"+": {}, "-": {}}
    for name, (transcript, left, right) in maps.items():
        p = trace_read(left, right)
        if name == "split":
            np.testing.assert_allclose(p, (np.trace(forward) / 3) ** 2, atol=2e-13)
        else:
            np.testing.assert_allclose(p, 1, atol=2e-13)
        trace_banks[name] = ledger(rng, transcript, p)
        for label, marked in zip(source_banks, stocks, strict=True):
            source_banks[label][name] = ledger(
                rng, transcript, compare_material(marked, left, right)
            )
    return {
        "route": route,
        "signs": signs,
        "trace": trace_banks,
        "same_source": source_banks,
    }


def acquire():
    inputs = json.loads(transport.EXCERPT.read_text())
    stations = []
    for lab, seed in zip(transport.writer.contacts.LABS, SEEDS, strict=True):
        rng = np.random.default_rng(seed)
        calibration = controls(rng)
        cases = {}
        for name, (source, blank, edge, clear, _, work, writer) in transport.cases(
            inputs, lab
        ):
            root, _, face, _ = closed.source_sites(inputs, name, edge, clear, writer)
            data = {"kind": "writer" if writer else "L13", "root": root, "face": face}
            cases[name] = data
            if face is None:
                continue
            if writer:
                np.testing.assert_allclose(work, [0, 1, 0, 0], atol=2e-13)
            gates = transport.gateway(source, blank, edge, 0, "retained", writer)
            stocks = arrivals(gates)
            data["parked"] = {
                label: ledger(rng, (), compare_material(stock, IDENTITY, IDENTITY))
                for label, stock in zip(("+", "-"), stocks, strict=True)
            }
            a, b = sorted(set(face) - {root})
            forward = (root, a, b, root)
            data["words"] = [
                compare_word(rng, route, signs, stocks)
                for route in (forward, forward[::-1])
                for signs in product((1, -1), repeat=3)
            ]
        stations.append(
            {"label": lab, "seed": seed, "controls": calibration, "cases": cases}
        )
    return {
        "design_sha256": digest(HERE / "DESIGN.md"),
        "acquisition_sha256": digest(Path(__file__)),
        "formation_sha256": digest(transport.EXCERPT),
        "closed_route_code_sha256": digest(Path(closed.__file__)),
        "transport_code_sha256": digest(Path(transport.__file__)),
        "writer_source_sha256": digest(transport.writer.STOCK),
        "angles": [(a.numerator, a.denominator) for a in ROOT_ANGLES],
        "stations": stations,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    if args.archive is not None and archive.extract(args.archive) != json.loads(
        transport.EXCERPT.read_text()
    ):
        raise SystemExit("USB byte ranges differ from the accession")
    data = (
        json.dumps(acquire(), separators=(",", ":"), allow_nan=False) + "\n"
    ).encode()
    if args.write:
        RECEIPT.write_bytes(gzip.compress(data, mtime=0))
    elif gzip.decompress(RECEIPT.read_bytes()) != data:
        raise SystemExit("Reference-pair records differ from the receipt")
    print("Reference-pair detector banks verified")


if __name__ == "__main__":
    main()
