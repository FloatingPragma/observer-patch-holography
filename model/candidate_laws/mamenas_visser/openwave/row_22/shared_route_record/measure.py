"""Compare sign-and-move records and the two-arm fringe on resolved returns."""

import argparse
import gzip
from itertools import product
import json
from pathlib import Path

import numpy as np

from ...observer_atlas.smart_batch.records import counts, digest
from ..closed_route import measure as closed
from ..encoded_cycle import measure as encoded
from ..source_orientation.measure import arrivals
from ..transported_phase import archive
from ..transported_phase import measure as transport

HERE = Path(__file__).resolve().parent
RECEIPT = HERE / "records.json.gz"
SHOTS = 2**34
CALIBRATION_SHOTS = 2**23
SEEDS = (302331, 302333)
SETTINGS = {
    "x": (np.array([[0, 1], [1, 0]]), 1),
    "y": (np.array([[0, -1j], [1j, 0]]), 1),
    "y_plus": (np.array([[0, -1j], [1j, 0]]), 1j),
    "y_minus": (np.array([[0, -1j], [1j, 0]]), -1j),
}
BITS = np.eye(2)


def detector(overlap, name, tagged):
    """Read the same analyzer with or without an orthogonal retained route flag."""
    axes, phase = SETTINGS[name]
    z = overlap * phase
    arm = np.array([[1, z.conjugate()], [z, 1]]) / 2
    effects = [(np.eye(2) + sign * axes) / 2 for sign in (1, -1)]
    if tagged:
        copy = np.eye(4)[:, [0, 3]]
        flagged = copy @ arm @ copy.T
        return [
            float(np.trace(flagged @ np.kron(np.outer(bit, bit), e)).real)
            for bit in BITS
            for e in effects
        ]
    return [float(np.trace(arm @ e).real) for e in effects] + [0, 0]


def routed(ports, route, signs):
    """Construct the three-port operation and independent stock-label calculation."""
    labels = [closed.booked_edge(a, b, "native") for a, b in zip(route, route[1:])]
    encoded.branch_audit(set(labels))
    identity = np.eye(27)
    combined = identity.copy()
    order = [0, 1, 2]  # Each number follows its material through the route.
    turns = [np.eye(3) for _ in order]
    for (a, b), edge, sign in zip(zip(route, route[1:]), labels, signs, strict=True):
        i, j = ports.index(a), ports.index(b)
        assert order[i] == 0 and order[j] != 0
        order[i], order[j] = order[j], order[i]
        swap = identity.reshape(3, 3, 3, 27).swapaxes(i, j).reshape(27, 27)
        matrix = sum(closed.operators(*edge, int(sign < 0)))
        local = []
        for k, stock_id in enumerate(order):
            cut = slice(3, 6) if stock_id == 0 else slice(0, 3)
            rotation = matrix[cut, cut] if k in (i, j) else np.eye(3)
            local.append(rotation)
            turns[stock_id] = rotation @ turns[stock_id]
        combined = np.kron(local[0], np.kron(local[1], local[2])) @ swap @ combined
    assert order == [0, 2, 1]
    np.testing.assert_allclose(combined.conj().T @ combined, identity, atol=2e-13)
    return combined, turns


def overlap(stocks, forward, reverse):
    whole = np.kron(stocks[0], np.kron(stocks[1], stocks[2]))
    value = np.trace(reverse[0].conj().T @ forward[0] @ whole)
    factors = [
        np.trace(b.conj().T @ a @ material)
        for a, b, material in zip(forward[1], reverse[1], stocks, strict=True)
    ]
    np.testing.assert_allclose(value, np.prod(factors), atol=2e-13, rtol=0)
    return complex(value), [complex(v) for v in factors]


def booking_failures(signs):
    prefix = []
    success = 1
    for sign in signs:
        dispositions = np.tile([0, 0.25, 0.25, 0], 2)
        dispositions[4 * (sign < 0) + transport.ARRIVAL] = 0
        prefix.extend(success * dispositions)
        success /= 4
    return prefix, success


def ledger(rng, gates, work, writer, word, terminal):
    challenge = np.array([4, 2, 2]) / 9 if writer else np.zeros(3)
    reached = 1 - sum(challenge)
    losses, success = booking_failures(word)
    pieces = [challenge]
    for g, last in zip(gates.trace(axis1=2, axis2=3).real, terminal, strict=True):
        gone = g[transport.ARRIVAL]
        other = g.copy()
        other[transport.ARRIVAL] = 0
        pieces.extend(
            (
                reached * other,
                reached * gone * np.asarray(losses),
                reached * gone * success * np.asarray(last),
            )
        )
    return counts(rng, work[:, None] * np.concatenate(pieces), SHOTS).tolist()


def compare(rng, ports, gates, marks, hosts, work, writer, signs):
    forward = routed(ports, (*ports, ports[0]), signs)
    reverse = routed(ports, (ports[0], ports[2], ports[1], ports[0]), signs)
    values = []
    calibrations = {}
    for label, mark in zip(("+", "-"), marks, strict=True):
        z, factors = overlap((mark, hosts[ports[1]], hosts[ports[2]]), forward, reverse)
        if signs == (1, 1, 1):
            np.testing.assert_allclose(z, 1, atol=2e-13)
        if signs == (1, -1, 1):
            np.testing.assert_allclose(factors[0], 1, atol=2e-13)
        values.append(z)
        calibrations[label] = [
            {
                axis: counts(
                    rng, detector(v, axis, False)[:2], CALIBRATION_SHOTS
                ).tolist()
                for axis in ("x", "y")
            }
            for v in factors
        ]
    records = {
        direction: ledger(rng, gates, work, writer, signs, [[1, 0, 0, 0]] * 2)
        for direction in ("cw", "ccw")
    }
    for label, private in (("coarse", False), ("private", True)):
        records[label] = {
            name: ledger(
                rng,
                gates,
                work,
                writer,
                signs,
                [detector(value, name, private) for value in values],
            )
            for name in SETTINGS
        }
    return {"signs": signs, "calibrations": calibrations, "records": records}


def acquire():
    inputs = json.loads(transport.EXCERPT.read_text())
    stations = []
    for lab, seed in zip(transport.writer.contacts.LABS, SEEDS, strict=True):
        rng = np.random.default_rng(seed)
        cases = {}
        for name, (source, blank, edge, clear, _, work, writer) in transport.cases(
            inputs, lab
        ):
            root, _, face, hosts = closed.source_sites(
                inputs, name, edge, clear, writer
            )
            row = {"kind": "writer" if writer else "L13", "root": root, "face": face}
            cases[name] = row
            if face is None:
                continue
            ports = (root, *sorted(set(face) - {root}))
            gates = transport.gateway(source, blank, edge, 0, "retained", writer)
            marks = arrivals(gates)
            row["words"] = [
                compare(rng, ports, gates, marks, hosts, work, writer, word)
                for word in product((1, -1), repeat=3)
            ]
        stations.append({"label": lab, "seed": seed, "cases": cases})
    return {
        "design_sha256": digest(HERE / "DESIGN.md"),
        "acquisition_sha256": digest(Path(__file__)),
        "formation_sha256": digest(transport.EXCERPT),
        "closed_route_code_sha256": digest(Path(closed.__file__)),
        "transport_code_sha256": digest(Path(transport.__file__)),
        "encoded_code_sha256": digest(Path(encoded.__file__)),
        "writer_source_sha256": digest(transport.writer.STOCK),
        "shots": SHOTS,
        "calibration_shots": CALIBRATION_SHOTS,
        "stations": stations,
    }


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--archive", type=Path)
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    if args.archive is not None and archive.extract(args.archive) != json.loads(
        transport.EXCERPT.read_text()
    ):
        raise SystemExit("USB byte ranges differ from the accession")
    body = (
        json.dumps(acquire(), separators=(",", ":"), allow_nan=False) + "\n"
    ).encode()
    if args.write:
        RECEIPT.write_bytes(gzip.compress(body, mtime=0))
    elif gzip.decompress(RECEIPT.read_bytes()) != body:
        raise SystemExit("Shared-route receiver bins differ from the receipt")
    print("Shared-route receiver and overlap banks verified")


if __name__ == "__main__":
    main()
