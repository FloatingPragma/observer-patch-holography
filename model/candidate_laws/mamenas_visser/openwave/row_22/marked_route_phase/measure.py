"""Measure the marked contribution with identical real receiving hosts."""

import argparse
import gzip
from itertools import product
import json
from pathlib import Path

import numpy as np

from ...observer_atlas.smart_batch.records import counts, digest
from ..closed_route import measure as closed
from ..encoded_cycle import measure as encoded
from ..shared_route_record import measure as shared
from ..source_orientation.measure import receiver
from ..transported_phase import archive
from ..transported_phase import measure as transport

HERE = Path(__file__).resolve().parent
RECEIPT = HERE / "records.json.gz"
SHOTS = shared.SHOTS
CALIBRATION_SHOTS = shared.CALIBRATION_SHOTS
SEEDS = (302361, 302363)
PLANES = ((0, 1), (0, 2), (1, 2))
GATE_SIGNS = ("+", "-")


def choices(source):
    np.testing.assert_allclose(source.imag, 0, atol=2e-13, rtol=0)
    plate = np.diag([1j, 1, 1])
    plus = plate @ source @ plate.conj().T
    minus = plate.conj() @ source @ plate.T
    np.testing.assert_allclose(minus, plus.conj(), atol=2e-13, rtol=0)
    np.testing.assert_allclose(np.diag(plus), np.diag(source), atol=2e-13)
    np.testing.assert_allclose(
        np.linalg.eigvalsh(plus), np.linalg.eigvalsh(source), atol=2e-13
    )
    return {"native": source, "plus": plus, "minus": minus, "mixed": (plus + minus) / 2}


def received(gates):
    stocks = []
    for selected in gates[:, transport.ARRIVAL]:
        weight = selected.trace().real
        np.testing.assert_allclose(weight, 0.25, atol=2e-13)
        stocks.append(
            selected.reshape(6, 6, 6, 6).trace(axis1=0, axis2=2)[3:, 3:] / weight
        )
    return stocks


def arrival_bank(rng, gates, work, writer, basis, stocks):
    challenge = np.array([4, 2, 2]) / 9 if writer else np.zeros(3)
    reach = 1 - sum(challenge)
    chunks = [challenge]
    for weight, stock in zip(gates.trace(axis1=2, axis2=3).real, stocks, strict=True):
        admitted = weight[transport.ARRIVAL]
        weight[transport.ARRIVAL] = 0
        polar = np.diag(basis.conj() @ stock @ basis.T).real
        chunks.extend((reach * weight, reach * admitted * polar))
    return counts(rng, work[:, None] * np.concatenate(chunks), SHOTS).tolist()


def calibrate(rng, matrix, standard, axis):
    value = np.trace(matrix @ standard)
    return counts(
        rng, shared.detector(value, axis, False)[:2], CALIBRATION_SHOTS
    ).tolist()


def compare_word(rng, ports, hosts, gates, stocks, work, writer, signs):
    route = (*ports, ports[0])
    forward = shared.routed(ports, route, signs)
    reverse = shared.routed(ports, route[::-1], signs)
    inverse_labels = [
        closed.booked_edge(a, b, "inverse") for a, b in zip(route, route[1:])
    ]
    inverse = encoded.follow(inverse_labels, signs[::-1])
    np.testing.assert_allclose(inverse, reverse[1][0].conj().T, atol=2e-13, rtol=0)
    relative = [b.conj().T @ a for a, b in zip(forward[1], reverse[1], strict=True)]
    native = inverse @ forward[1][0]
    np.testing.assert_allclose(native, relative[0], atol=2e-13, rtol=0)
    cubed = np.linalg.matrix_power(native, 3)
    opposed = [np.trace(G @ host) for G, host in zip(relative[1:], hosts, strict=True)]
    np.testing.assert_allclose(np.imag(opposed), 0, atol=2e-13, rtol=0)
    sources = {}
    repeated = {}
    for label, ensemble in stocks.items():
        values = []
        for marked in ensemble:
            value, _ = shared.overlap((marked, *hosts), forward, reverse)
            measured = [
                float(np.diag(basis.conj() @ marked @ basis.T).real @ [1, -1, 0])
                for basis in (receiver(i, j)[1]["circular"] for i, j in PLANES)
            ]
            terms = [(native[i, j] - native[j, i]).real / 2 for i, j in PLANES]
            np.testing.assert_allclose(
                value.imag,
                float(np.dot(terms, measured)) * np.prod(opposed).real,
                atol=2e-13,
                rtol=0,
            )
            values.append(value)
        sources[label] = {
            axis: shared.ledger(
                rng,
                gates[label],
                work,
                writer,
                signs,
                [shared.detector(apply(v), "y", False) for v in values],
            )
            for axis, apply in (("y", lambda z: z), ("reversed_y", np.conj))
        }
        if label in ("plus", "minus"):
            repeated[label] = {
                sign: calibrate(rng, cubed, marked, "x")
                for sign, marked in zip(GATE_SIGNS, ensemble, strict=True)
            }
    coefficients = [
        calibrate(rng, native, receiver(i, j)[0]["plus"], "y") for i, j in PLANES
    ]
    host_readings = [
        calibrate(rng, operation, host, "x")
        for operation, host in zip(relative[1:], hosts, strict=True)
    ]
    return {
        "signs": signs,
        "coefficients": coefficients,
        "hosts": host_readings,
        "records": sources,
        "cubic": repeated,
    }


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
            real_hosts = [hosts[p].real if writer else hosts[p] for p in ports[1:]]
            for h in real_hosts:
                np.testing.assert_allclose(h.imag, 0, atol=2e-13)
            sources = choices(source)
            if name.endswith("/matched_vacancy"):
                for rho in sources.values():
                    np.testing.assert_allclose(rho, source, atol=2e-13)
            gates = {
                mode: transport.gateway(rho, blank, edge, 0, "retained", writer)
                for mode, rho in sources.items()
            }
            for bank in gates.values():
                np.testing.assert_allclose(
                    bank.trace(axis1=2, axis2=3),
                    gates["native"].trace(axis1=2, axis2=3),
                    atol=2e-13,
                )
            marks = {label: received(gate) for label, gate in gates.items()}
            np.testing.assert_allclose(
                marks["plus"], np.conj(marks["minus"]), atol=2e-13
            )
            for mode in ("native", "mixed"):
                np.testing.assert_allclose(np.imag(marks[mode]), 0, atol=2e-13)
            row["arrivals"] = {
                mode: {
                    f"{i}{j}": arrival_bank(
                        rng,
                        gate,
                        work,
                        writer,
                        receiver(i, j)[1]["circular"],
                        marks[mode],
                    )
                    for i, j in PLANES
                }
                for mode, gate in gates.items()
            }
            row["words"] = [
                compare_word(rng, ports, real_hosts, gates, marks, work, writer, signs)
                for signs in product((1, -1), repeat=3)
            ]
        stations.append({"label": lab, "seed": seed, "cases": cases})
    return {
        "design_sha256": digest(HERE / "DESIGN.md"),
        "acquisition_sha256": digest(Path(__file__)),
        "formation_sha256": digest(transport.EXCERPT),
        "closed_route_code_sha256": digest(Path(closed.__file__)),
        "transport_code_sha256": digest(Path(transport.__file__)),
        "shared_route_code_sha256": digest(Path(shared.__file__)),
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
        raise SystemExit("Marked phase counts differ from the receipt")
    print("Marked phase transfer, route and cubic control banks verified")


if __name__ == "__main__":
    main()
