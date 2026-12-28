"""Test source exchanges on each detector, retaining the independent later probes."""

from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
from itertools import combinations
import gzip
import json
from pathlib import Path

import numpy as np

from acquire import capture, prepare, reserve, Settlement
from read import audit_flights, chart, gate_counts, inner, probe_path, sqrt_enclosure

HERE = Path(__file__).resolve().parent


def acquire():
    a = prepare(0, seed=1879)
    cold = Settlement(a).advance()
    n = int(a.active.sum())
    near = a.near[:n].tolist()
    data = dict(
        seed=a.seed,
        coldFingerprint=cold.fingerprint(),
        protocolSHA256=sha256((HERE / "EXCHANGE.md").read_bytes()).hexdigest(),
        sink=a.sink,
        near=near,
        intake=a.priority[:n].tolist(),
        coldCredits=cold.credit[:n].tolist(),
        coldHands=cold.hand[:n].tolist(),
        coldSent=cold.sent[:n].tolist(),
        arms={},
        pairs=[],
    )
    for u, peers in enumerate(near):
        if a.sink in peers:
            continue
        for v, w in combinations(peers, 2):
            names = []
            for high, low in ((v, w), (w, v)):
                menu = sorted(
                    [high] * 3 + [p for p in near[low] if p != u and p != a.sink]
                )
                assert u not in menu
                name = f"{u}/" + ",".join(map(str, menu))
                names.append(name)
                if name in data["arms"]:
                    continue
                z = reserve(cold, Counter([*menu, u]))
                trial = capture(z, menu, a, n)
                terminal = dict(hand=z.hand[:n].tolist(), stock=z.stock[:n].tolist())
                probe = capture(z, [u], a, n)
                assert all(
                    np.array_equal(val, expected)
                    for val, expected in zip(
                        (z.stock, z.hand, z.sent), z.expected, strict=True
                    )
                )
                data["arms"][name] = dict(
                    menu=menu, trial=trial, terminal=terminal, probe=probe
                )
            data["pairs"].append(dict(gate=u, pair=[v, w], arms=names))
    return data


def summarize(data):
    verified = sum(
        sum(audit_flights(data, r["trial"], r["menu"])) for r in data["arms"].values()
    )
    tests = []
    for spec in data["pairs"]:
        u = spec["gate"]
        v, w = spec["pair"]
        first, second = [data["arms"][name] for name in spec["arms"]]
        assert first["terminal"] == second["terminal"]
        assert first["terminal"]["stock"] == [1] * len(data["near"])
        for station, peers in enumerate(data["near"]):
            sides = [
                Counter(x % 8 for x in bytes.fromhex(r["trial"]["words"][station]))
                for r in (first, second)
            ]
            for op in range(3):
                assert sides[0][op] - sides[1][op] == int(station == v) - int(
                    station == w
                )
        measurements = [
            gate_counts(r["trial"], u, data["near"][u], data["intake"][u])
            for r in (first, second)
        ]
        delta = [c - d for (_, c), (_, d) in zip(*measurements)]
        assert delta == [int(s == v) - int(s == w) for s in data["near"][u]]
        probe1, probe2 = [probe_path(data, r["probe"], u) for r in (first, second)]
        assert probe1 == probe2
        entry = []
        for who in (first, second):
            journal = bytes.fromhex(who["trial"]["words"][u])
            credit = data["coldCredits"][u]
            read = []
            for word in journal:
                op = word % 8
                if op >= 3:
                    credit += 1
                    read.append([data["intake"][u][op - 3], credit])
            entry.append(read)
        tests.append(
            dict(
                gate=u,
                neighbours=[v, w],
                menus=[first["menu"], second["menu"]],
                issuesAndReceipts=measurements,
                receiptLists=entry,
                identicalProbeLegs=len(probe1),
                firstSubsequentPayee=probe1[0][1],
            )
        )
    counts = Counter(t["gate"] for t in tests)
    assert counts and all(n == 3 for n in counts.values())
    # The calibrated ray at station 3 is proportional to chord length.
    positions, gram = chart()
    peers = data["near"][3]
    delta = [[b - a for a, b in zip(positions[3], positions[v])] for v in peers]
    assert all(sum(d[i] for d in delta) == 0 for i in range(3))
    scale_squared = inner(delta[0], delta[0], gram)
    for test in tests:
        if test["gate"] == 3:
            left, right = [delta[peers.index(v)] for v in test["neighbours"]]
            difference = [a - b for a, b in zip(left, right)]
            square = inner(difference, difference, gram) / scale_squared
            test["conditionalRecoilDifferenceSquared"] = str(square)
            test["conditionalDifferenceMicrounits"] = sqrt_enclosure(square)
    equal_budget = Counter(
        t["gate"] for t in tests if len(t["menus"][0]) == len(t["menus"][1])
    )
    return dict(
        gatesWithAllEqualBudgets=sum(c == 3 for c in equal_budget.values()),
        gates=len(counts),
        comparedPairs=len(tests),
        distinctArms=len(data["arms"]),
        verifiedScienceLegs=verified,
        unequalGrantTotal=sum(len(t["menus"][0]) != len(t["menus"][1]) for t in tests),
        tests=tests,
    )


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    parser.add_argument("--books-only", action="store_true")
    args = parser.parse_args()
    book = HERE / "exchange-books.json.gz"
    records = HERE / "exchange.json"
    if args.books_only:
        data = json.loads(gzip.decompress(book.read_bytes()))
    else:
        data = acquire()
        raw = json.dumps(data, separators=(",", ":")).encode()
        if args.write:
            book.write_bytes(gzip.compress(raw, mtime=0))
        else:
            assert gzip.decompress(book.read_bytes()) == raw
    result = summarize(data)
    if args.write:
        records.write_text(json.dumps(result, indent=2) + "\n")
    else:
        assert result == json.loads(records.read_bytes())
    print({k: v for k, v in result.items() if k != "tests"})
