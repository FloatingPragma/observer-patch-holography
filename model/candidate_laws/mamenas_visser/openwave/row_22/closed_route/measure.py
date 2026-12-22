"""Acquire parked and closed-route detector records on gateway arrivals."""

import argparse
import gzip
import json
from pathlib import Path

import numpy as np

from model.executable_model import cell
from model.experiments.mamenas_visser_formation.reference import operators
from ...observer_atlas.smart_batch.records import counts, digest
from ..source_orientation.measure import arrivals, receiver
from ..transported_phase import archive
from ..transported_phase import measure as transport

HERE = Path(__file__).resolve().parent
RECEIPT = HERE / "records.json.gz"
SEEDS = (302291, 302293)
SECTOR_01 = transport.ARRIVAL
LABELLING = set(transport.LAW.LABELLING)
BOARDS = cell()
BASIS = {"axis": np.eye(3)}
BASIS.update(
    {f"{i}{j}": receiver(i, j)[1]["linear"] for i, j in ((0, 1), (0, 2), (1, 2))}
)


def opposite_labels():
    spatial, second = transport.LAW.port_vectors()
    opposite = np.argmin(np.linalg.norm(spatial[:, None, :] + spatial, axis=2), axis=1)
    np.testing.assert_allclose(spatial[opposite], -spatial, atol=1e-13)
    np.testing.assert_allclose(second[opposite], -second, atol=1e-13)
    return opposite.tolist()


ANTIPODE = opposite_labels()


def turn(edge, sign):
    return sum(operators(*edge, int(sign < 0)))[3:, 3:]


def booked_edge(p, q, mode):
    canonical = tuple(sorted((p, q)))
    assert canonical in LABELLING
    if mode == "reorder":
        return canonical[::-1]
    if mode == "inverse":
        a, b = canonical
        opposite = ANTIPODE[b], ANTIPODE[a]
        assert tuple(sorted(opposite)) in LABELLING
        np.testing.assert_allclose(
            turn(opposite, -1), turn(canonical, -1).conj().T, atol=2e-13, rtol=0
        )
        return opposite
    return canonical


def returned(start, hosts, route, labels, sign):
    """Carry the same mark and retain both post-contact materials at each step."""
    selected = int(sign < 0)
    marked = start.copy()
    stored = hosts.copy()
    word = np.eye(3)
    prior = 1.0
    records = []
    for (p, q), edge in zip(zip(route, route[1:]), labels, strict=True):
        bank = transport.gateway(marked, stored.pop(q), edge, 0, "retained")
        weights = bank.trace(axis1=2, axis2=3).real
        mass = weights[selected, SECTOR_01]
        np.testing.assert_allclose(mass, 0.25, atol=2e-13, rtol=0)
        weights[selected, SECTOR_01] = 0
        records.append(prior * weights.reshape(8))
        joint = bank[selected, SECTOR_01].reshape(6, 6, 6, 6)
        stored[p] = joint.trace(axis1=1, axis2=3)[:3, :3] / mass
        marked = joint.trace(axis1=0, axis2=2)[3:, 3:] / mass
        word = turn(edge, sign) @ word
        prior *= mass
        np.testing.assert_allclose(
            marked, word @ start @ word.conj().T, atol=4e-13, rtol=0
        )
    return np.concatenate(records) if records else np.empty(0), marked, prior


def arms(root, neighbour, face):
    backtrack = (root, neighbour, root)
    result = {
        "start": ((root,), 1, ()),
        "backtrack": (backtrack, -1, ("native", "native")),
        "reorder": (backtrack, -1, ("native", "reorder")),
        "adjoint": (backtrack, -1, ("native", "inverse")),
        "positive": (backtrack, 1, ("native", "native")),
    }
    if face is not None:
        a, b = sorted(v for v in face if v != root)
        forward = (root, a, b, root)
        reverse = forward[::-1]
        result.update(
            {
                "face_forward": (forward, -1, ("native",) * 3),
                "face_reverse": (reverse, -1, ("native",) * 3),
                "face_three": ((root,) + forward[1:] * 3, -1, ("native",) * 9),
                "face_forward_reverse": (forward + reverse[1:], -1, ("native",) * 6),
                "face_forward_inverse": (
                    forward + reverse[1:],
                    -1,
                    ("native",) * 3 + ("inverse",) * 3,
                ),
            }
        )
    return result


def source_sites(inputs, name, edge, clear, writer):
    if writer:
        root = edge[1]
        hosts = {port: clear for port in range(12) if port != root}
        neighbour = min(BOARDS.neighbours[root])
    else:
        source_cell = int(name.split("/")[1].split(":")[0])
        sample = next(
            row for row in inputs["samples"] if row["source"]["cell"] == source_cell
        )
        root = sample["gateway_ports"][1]
        neighbour = sample["reference_port"]
        observed = sample["receiver"]
        word = archive.SPHERE.first_word(observed)
        hosts = {
            port: archive.stock(observed, port, 0)
            for port, kind in enumerate(word)
            if kind == 0 and port != root
        }
    face = next(
        (
            face
            for face in BOARDS.faces()
            if root in face and all(port == root or port in hosts for port in face)
        ),
        None,
    )
    assert neighbour in hosts
    return root, neighbour, face, hosts


def acquire_arm(rng, gates, starting, work, null, hosts, route, sign, modes):
    labels = [booked_edge(p, q, mode) for p, q, mode in zip(route, route[1:], modes)]
    assert len(labels) == len(route) - 1 and route[0] == route[-1]
    starts = 2 ** (26 + 2 * len(labels))
    challenge = np.array([4, 2, 2]) / 9 if null else np.zeros(3)
    reach = 1 - sum(challenge)
    transfers = gates.trace(axis1=2, axis2=3).real
    analysed = []
    for gateway, original in zip(transfers, starting, strict=True):
        delivered = gateway[SECTOR_01]
        other = gateway.copy()
        other[SECTOR_01] = 0
        losses, end, completed = returned(original, hosts, route, labels, sign)
        np.testing.assert_allclose(
            completed, 4.0 ** -len(labels), atol=1e-15, rtol=1e-12
        )
        if "inverse" in modes or sign > 0:
            np.testing.assert_allclose(end, original, atol=5e-13, rtol=0)
        analysed.append(
            (
                np.concatenate([reach * other, reach * delivered * losses]),
                reach * delivered * completed,
                end,
            )
        )
    panels = {}
    for setting, basis in BASIS.items():
        parts = [challenge]
        for prefix, fraction, marked in analysed:
            probabilities = np.diag(basis.conj() @ marked @ basis.T).real
            parts.extend((prefix, fraction * probabilities))
        bank = counts(rng, work[:, None] * np.concatenate(parts), starts)
        panels[setting] = bank.tolist()
    return {
        "route": route,
        "starts": starts,
        "generator_tape": labels,
        "route_sign": sign,
        "panels": panels,
    }


def acquire():
    inputs = json.loads(transport.EXCERPT.read_text())
    stations = []
    for lab, seed in zip(transport.writer.contacts.LABS, SEEDS, strict=True):
        rng = np.random.default_rng(seed)
        cases = {}
        for name, (source, blank, edge, clear, _, work, null) in transport.cases(
            inputs, lab
        ):
            gates = transport.gateway(source, blank, edge, 0, "retained", null)
            starting = arrivals(gates)
            root, neighbour, face, hosts = source_sites(inputs, name, edge, clear, null)
            cases[name] = {
                "kind": "writer" if null else "L13",
                "root": root,
                "neighbour": neighbour,
                "face": face,
                "arms": {
                    key: acquire_arm(
                        rng, gates, starting, work, null, hosts, route, sign, modes
                    )
                    for key, (route, sign, modes) in arms(root, neighbour, face).items()
                },
            }
        stations.append({"label": lab, "seed": seed, "cases": cases})
    return {
        "design_sha256": digest(HERE / "DESIGN.md"),
        "acquisition_sha256": digest(Path(__file__)),
        "formation_sha256": digest(transport.EXCERPT),
        "transport_code_sha256": digest(Path(transport.__file__)),
        "writer_source_sha256": digest(transport.writer.STOCK),
        "stations": stations,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    if args.archive is not None:
        if archive.extract(args.archive) != json.loads(transport.EXCERPT.read_text()):
            raise SystemExit("The USB source records differ from the accession")
    data = (
        json.dumps(acquire(), separators=(",", ":"), allow_nan=False) + "\n"
    ).encode()
    if args.write:
        RECEIPT.write_bytes(gzip.compress(data, mtime=0))
    elif gzip.decompress(RECEIPT.read_bytes()) != data:
        raise SystemExit("Closed-route receiver counts differ from the receipt")
    print("Closed-route receiver banks verified")


if __name__ == "__main__":
    main()
