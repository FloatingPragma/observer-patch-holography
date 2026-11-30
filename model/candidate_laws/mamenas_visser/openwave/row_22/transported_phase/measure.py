"""Join transported material, recorded gateway branches and the terminal phase reader."""

import argparse
import gzip
import json
from itertools import product
from pathlib import Path

import numpy as np

from model.experiments.mamenas_visser_formation.reference import operators
from ..transported_fusion import measure as writer
from ..native_twist.__main__ import I, SWAP, TAGS, exchange
from ...observer_atlas.smart_batch.records import counts, digest, radius
from . import archive

HERE = Path(__file__).resolve().parent
EXCERPT = HERE / "formation.json"
RECEIPT = HERE / "records.json.gz"
SHOTS = 2**22
SEEDS = (302261, 302263)
SETTINGS = tuple(product((-1, 0, 1), (-1, 0, 1), ("X", "Y"), (False, True)))
SIGNS = writer.SIGNS
LAW = writer.law
EFFECTS = [np.kron(LAW.SECTORS[a], LAW.SECTORS[b]) for a, b in TAGS]
ARRIVAL = TAGS.index((0, 1))


def gateway(source, clear, edge, twist, mode, null=False):
    initial = np.kron(writer.embedded(source, 1), writer.embedded(clear, 0))
    gate = exchange(twist)
    records = []
    for index, sign in enumerate(SIGNS):
        p = (I + sign * gate) / 2
        compared = p @ initial @ p
        if mode == "posted":
            compared = np.trace(compared).real * initial
        kraus = LAW.pair_kraus(operators(*edge, 0 if null or sign == 1 else 1))
        row = []
        for op in kraus:
            out = op @ compared @ op.conj().T
            row.append(out)
        records.append(row)
    assert abs(sum(np.trace(v).real for row in records for v in row) - 1) < 2e-12
    return np.array(records)


def detector(source, clear, edge, twist, quadrature, flag):
    initial = np.kron(writer.embedded(source, 1), writer.embedded(clear, 0))
    phase = 1 if quadrature == "X" else -1j
    plate = np.kron(LAW.SECTORS[0] + phase * LAW.SECTORS[1], np.eye(6))
    analyzer = plate @ exchange(twist) @ plate.conj().T
    output = np.zeros((2, 5, 2))
    for index, sign in enumerate(SIGNS):
        p = (I + sign * SWAP) / 2
        turn = sum(operators(*edge, 0 if sign == 1 else 1))
        unitary = np.kron(turn, turn)
        compared = unitary @ p @ initial @ p @ unitary.conj().T
        branches = [e @ compared @ e for e in EFFECTS] if flag else [compared]
        for k, branch in enumerate(branches, 1 if flag else 0):
            out = [np.trace((I + s * analyzer) @ branch).real / 2 for s in SIGNS]
            output[index, k] = out
    assert abs(output.sum() - 1) < 2e-12
    return output


def cases(inputs, lab):
    banks = json.loads(writer.STOCK.read_bytes())
    chart = writer.geometry(0)
    posting = banks["stations"][str(lab)]["writer"]
    post, pin, blank, _ = writer.stock_source(posting)
    assert posting["null_runs"][-1]["s"] == 0
    path = banks["stations"][str(lab)]["boards"]["20"]["held_work"]["distances"]["5"][
        "shortest_route"
    ]
    for a, b in writer.EXITS:
        edge = (chart["gateway"][a][b], chart["gateway"][b][a])
        assert not chart["mask"](path) & chart["mask"]([a, b])
        writer.cross_plan(
            tuple(sorted(chart["gateway"][a].values())),
            tuple(sorted(chart["gateway"][b].values())),
            *edge,
        )
        for label, source in (("pin", pin), ("matched_vacancy", np.eye(3) / 3)):
            returned, work = writer.write_and_read(source, post, "pin", posting, a > b)
            # The terminal review uses the same physical staged writer contacts.
            yield (
                f"writer/{a}-{b}/{label}",
                (returned, blank, edge, blank, writer.contacts.EDGE, work, True),
            )
    for row in inputs["samples"]:
        source, received = row["source"], row["receiver"]
        a, b = row["gateway_ports"]
        local = row["reference_port"]
        edge = (a, b) if source["cell"] < received["cell"] else (b, a)
        yield (
            f"L13/{source['cell']}:{a}/{received['cell']}:{b}",
            (
                archive.stock(source, a, 1),
                archive.stock(received, b, 0),
                edge,
                archive.stock(received, local, 0),
                tuple(sorted((b, local))),
                np.ones(1),
                False,
            ),
        )


def probability_bank(gates, clear, terminal_edge, work, null, setting):
    terminal_twist, quad, flag = setting
    weight = gates.trace(axis1=2, axis2=3).real
    challenges = np.array([4, 2, 2]) / 9 if null else np.zeros(3)
    admitted = 1 - challenges.sum()
    arrivals = []
    for full_block, mass in zip(gates[:, ARRIVAL], weight[:, ARRIVAL], strict=True):
        if mass <= 1e-14:
            arrivals.append(np.zeros((2, 5, 2)))
            continue
        receiver = full_block.reshape(6, 6, 6, 6).trace(axis1=0, axis2=2)[3:, 3:] / mass
        reading = detector(receiver, clear, terminal_edge, terminal_twist, quad, flag)
        arrivals.append(mass * reading)
    terminal = np.array(arrivals)
    ordinary = weight.copy()
    ordinary[:, ARRIVAL] = 0
    combined = np.r_[
        challenges, admitted * ordinary.ravel(), admitted * terminal.ravel()
    ]
    return work[:, None] * combined


def acquire(inputs):
    stations = []
    for lab, seed in zip(writer.contacts.LABS, SEEDS, strict=True):
        rng = np.random.default_rng(seed)
        all_cases = {}
        for name, (source, blank, edge, clear, terminal_edge, work, null) in cases(
            inputs, lab
        ):
            gates = {
                k: gateway(source, blank, edge, k, "retained", null) for k in (-1, 0, 1)
            }
            for gate in gates.values():
                np.testing.assert_allclose(gate, gates[0], atol=6e-13, rtol=0)
            posted = gateway(source, blank, edge, 0, "posted", null)
            assert np.max(abs(posted[:, ARRIVAL])) < 2e-13
            posted_read = counts(
                rng,
                probability_bank(
                    posted, clear, terminal_edge, work, null, (0, "X", False)
                ),
                SHOTS,
            )
            assert not posted_read[:, 11:].any()
            settings = []
            for gateway_twist, terminal_twist, quad, flag in SETTINGS:
                law = probability_bank(
                    gates[gateway_twist],
                    clear,
                    terminal_edge,
                    work,
                    null,
                    (terminal_twist, quad, flag),
                )
                bank = counts(rng, law, SHOTS)
                terminals = (
                    bank[:, 11:].reshape(len(work), 2, 2, 5, 2).sum(axis=(0, 1, 3))
                )
                n = int(terminals.sum())
                observed = float(np.array(SIGNS) @ terminals @ np.array(SIGNS) / n)
                angle = 2 * np.pi * terminal_twist / 3
                want = (
                    0.0 if flag else (np.cos(angle) if quad == "X" else np.sin(angle))
                )
                exact = law[:, 11:].reshape(len(work), 2, 2, 5, 2).sum(axis=(0, 1, 3))
                np.testing.assert_allclose(
                    np.array(SIGNS) @ exact @ np.array(SIGNS) / exact.sum(),
                    want,
                    atol=6e-13,
                    rtol=0,
                )
                error = radius(n, 2)
                assert abs(observed - want) <= error
                if not flag and quad == "Y" and terminal_twist:
                    assert abs(observed) > error and np.sign(observed) == terminal_twist
                settings.append(
                    {
                        "counts": bank.tolist(),
                        "arrivals": n,
                        "sign_mean": observed,
                        "radius": error,
                    }
                )
            all_cases[name] = {
                "gateway_generators": edge,
                "terminal_generators": terminal_edge,
                "posted_counts": posted_read.tolist(),
                "banks": settings,
            }
        stations.append({"seed": seed, "writer_station": lab, "cases": all_cases})
    return {
        "formation_sha256": digest(EXCERPT),
        "design_sha256": digest(HERE / "DESIGN.md"),
        "writer_source_sha256": digest(writer.STOCK),
        "acquisition_sha256": digest(Path(__file__)),
        "archive_reader_sha256": digest(Path(archive.__file__)),
        "shots": SHOTS,
        "settings": SETTINGS,
        "stations": stations,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    if args.archive is not None:
        found = archive.extract(args.archive)
        payload = json.dumps(found, indent=1) + "\n"
        if args.write:
            EXCERPT.write_text(payload)
        elif EXCERPT.read_text() != payload:
            raise SystemExit("Formation excerpt differs from the archive")
    result = acquire(json.loads(EXCERPT.read_text()))
    payload = (
        json.dumps(result, separators=(",", ":"), allow_nan=False) + "\n"
    ).encode()
    if args.write:
        RECEIPT.write_bytes(gzip.compress(payload, mtime=0))
    elif gzip.decompress(RECEIPT.read_bytes()) != payload:
        raise SystemExit("Phase receipt differs")
    print("Verified gateway and terminal phase banks at both stations.")


if __name__ == "__main__":
    main()
