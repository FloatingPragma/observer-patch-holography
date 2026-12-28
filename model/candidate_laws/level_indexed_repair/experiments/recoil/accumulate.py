"""Read a three-input momentum contrast from one gate and its three paying neighbours."""

from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
from itertools import product
import gzip
import json
from pathlib import Path

import numpy as np
from acquire import capture, prepare, reserve, Settlement
from read import audit_flights, probe_path

HERE = Path(__file__).resolve().parent
GATE = 3
BLOCKS = 4


def acquire():
    a = prepare(0, seed=1901)
    cold = Settlement(a).advance()
    n = int(a.active.sum())
    near = a.near[:n].tolist()
    peers = near[GATE]
    assert all(a.sink not in near[v] for v in peers)
    common = {p for v in peers for p in near[v]}
    menus = []
    for v in peers:
        grants = Counter(common)
        grants[v] += 3
        grants.subtract(near[v])
        assert min(grants.values()) >= 0 and grants[GATE] == 0
        menus.append(sorted(grants.elements()))
    assert len(set(map(len, menus))) == 1
    data = dict(
        sink=a.sink,
        near=near,
        intake=a.priority[:n].tolist(),
        menus=menus,
        coldCredits=cold.credit[:n].tolist(),
        coldFingerprint=cold.fingerprint(),
        protocolSHA256=sha256((HERE / "ACCUMULATION.md").read_bytes()).hexdigest(),
        runs=[],
    )
    for choice in product(range(3), repeat=BLOCKS):
        grants = [u for v in choice for u in menus[v]]
        z = reserve(cold, Counter([*grants, GATE]))
        trial = capture(z, grants, a, n)
        closing = dict(hands=z.hand[:n].tolist(), holdings=z.stock.tolist())
        probe = capture(z, [GATE], a, n)
        assert all(
            np.array_equal(val, expected)
            for val, expected in zip((z.stock, z.hand, z.sent), z.expected, strict=True)
        )
        data["runs"].append(
            dict(choice=list(choice), trial=trial, closing=closing, probe=probe)
        )
    return data


def readings(data, trial):
    # Inputs are local payment records and commissioned door correspondences.
    # This calculation sees neither the source program nor any internal cuts.
    neighbours = data["near"][GATE]
    incoming = data["intake"][GATE]
    counts = Counter(b % 8 for b in bytes.fromhex(trial["words"][GATE]))
    at_gate = [counts[3 + incoming.index(u)] for u in neighbours]
    at_senders = []
    for u in neighbours:
        door = data["near"][u].index(GATE)
        at_senders.append(sum(b % 8 == door for b in bytes.fromhex(trial["words"][u])))
    return at_gate, at_senders


def decode(counts, trained):
    return [
        n - base + extra
        for n, base, extra in zip(counts, trained, (BLOCKS, 0, 0), strict=True)
    ]


def audit(data):
    training = data["runs"][0]
    baseline = readings(data, training["trial"])[0]
    reference = probe_path(data, training["probe"], GATE)
    classes = Counter()
    clock = None
    routes = 0
    for run in data["runs"]:
        actual, independent = readings(data, run["trial"])
        decision = decode(actual, baseline)
        assert decision == decode(independent, baseline)
        truth = run["choice"]
        assert decision == [truth.count(j) for j in range(3)]
        classes[tuple(decision)] += 1
        assert (
            run["closing"] == training["closing"]
            and probe_path(data, run["probe"], GATE) == reference
        )
        grants = [u for v in truth for u in data["menus"][v]]
        routes += sum(audit_flights(data, run["trial"], grants))
        if truth == [1] * BLOCKS:

            def gatebook(arm):
                credit = data["coldCredits"][GATE]
                result = []
                for word in bytes.fromhex(arm["trial"]["words"][GATE]):
                    op = word % 8
                    if op >= 3:
                        credit += 1
                        result.append([credit, data["intake"][GATE][op - 3]])
                return result

            first, second = gatebook(training), gatebook(run)
            changed = next((a, b) for a, b in zip(first, second, strict=True) if a != b)
            clock = dict(
                trainingCounts=baseline,
                otherCounts=actual,
                firstDifferentReceipt=changed,
                finalCredit=first[-1][0],
            )
    assert len(classes) == 15 and sum(classes.values()) == 81
    return dict(
        gate=GATE,
        neighbours=data["near"][GATE],
        menus=data["menus"],
        sourceWordLength=BLOCKS,
        recoveredMultiplicities=len(classes),
        testedWords=sum(classes.values()),
        commonProbeLength=len(reference),
        firstSubsequentPayee=reference[0][1],
        verifiedScienceLegs=routes,
        clock=clock,
        classes=[
            dict(counts=list(k), permutations=v) for k, v in sorted(classes.items())
        ],
    )


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    parser.add_argument("--books-only", action="store_true")
    args = parser.parse_args()
    book = HERE / "accumulation-books.json.gz"
    if args.books_only:
        data = json.loads(gzip.decompress(book.read_bytes()))
    else:
        data = acquire()
        raw = json.dumps(data, separators=(",", ":")).encode()
        if args.write:
            book.write_bytes(gzip.compress(raw, mtime=0))
        else:
            assert gzip.decompress(book.read_bytes()) == raw
    result = audit(data)
    file = HERE / "accumulation.json"
    # Compare the JSON representation to keep tuple encoding canonical.
    report = json.dumps(result, indent=2) + "\n"
    if args.write:
        file.write_text(report)
    else:
        assert file.read_text() == report
    print({k: v for k, v in result.items() if k != "classes"})
