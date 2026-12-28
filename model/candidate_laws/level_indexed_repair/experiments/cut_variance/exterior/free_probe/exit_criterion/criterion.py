"""Cyclic re-entry test and independent bilateral reading of retained exits."""

import argparse
from collections import Counter
import gzip
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from read import after_source, book, door, trace  # noqa: E402

OPENINGS = [(level, seed) for level in (0, 1) for seed in (1499, 1500, 1501)]


def release(graph, initial, u, sink):
    hands = bytearray(initial)
    route = []
    while u != sink:
        k = hands[u]
        route.append((u, k))
        hands[u] = (k + 1) % 3
        u = graph[u][k]
    return route, hands


def forecast(state, sink):
    graph = [()] * sink
    hands = bytearray(sink)
    for h, r in state.items():
        graph[h] = r["near"]
        hands[h] = r["hand"]
    isolated = {h: release(graph, hands, h, sink) for h in sorted(state)}
    counts = {"sameLauncher": Counter(), "distinctLaunchers": Counter()}
    cases = []
    for s, (first, after) in isolated.items():
        exit_h, exit_side = first[-1]
        for p, (alone, _) in isolated.items():
            c = counts["sameLauncher" if s == p else "distinctLaunchers"]
            if alone[-1] != first[-1]:
                # Protected by the two-source count theorem.
                c["differentIsolated"] += 1
                continue
            later, _ = release(graph, after, p, sink)
            visits = [(i, k) for i, (h, k) in enumerate(later) if h == exit_h]
            assert [k for _, k in visits] == [
                (exit_side + 1 + j) % 3 for j in range(len(visits))
            ]
            # With one live unit the two necessary excursions cannot overlap.
            assert len(visits) <= 3
            repeated = later[-1] == first[-1]
            assert repeated == (len(visits) == 3)
            if repeated:
                assert graph[exit_h].count(sink) == 1
                if p != s:
                    cases.append([s, p, exit_h, exit_side])
            c["equalRetained" if repeated else "equalChanged"] += 1
    for section, c in counts.items():
        counts[section] = {
            key: c[key]
            for key in ("differentIsolated", "equalChanged", "equalRetained")
        }
    return counts, cases


def inspect(state, sink, s, p, raw):
    arm_exits = []
    arm_counts = []
    result = {}
    for name, (a, b) in (("sourceFirst", (s, p)), ("probeFirst", (p, s))):
        first, second = raw[name]
        fst, t0 = trace(state, first, a, sink)
        snd, t1 = trace(after_source(state, book(first)), second, b, sink)
        last = door(fst[-1])
        arm_exits.append([last, door(snd[-1])])
        arm_counts.append(t0 + t1)
        h, k = last
        where = [i for i, t in enumerate(snd) if t["ticket"][0] == h]
        assert len(where) == 3 and where[-1] == len(snd) - 1
        assert [snd[i]["ticket"][1] for i in where] == [(k + 1) % 3, (k + 2) % 3, k]
        loops = []
        for i, j in zip(where, where[1:]):
            assert snd[i]["to"] != sink and snd[j - 1]["to"] == h
            loops.append(
                dict(departure=snd[i], returnPayment=snd[j - 1], payments=j - i)
            )
        result[name] = dict(
            initialFlight=len(fst),
            nextFlight=len(snd),
            firstTerminal=fst[-1],
            excursions=loops,
            lastTerminal=snd[-1],
        )
    assert arm_exits[0] == arm_exits[1] and len(set(arm_exits[0])) == 1
    assert arm_counts[0] == arm_counts[1]
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Verification needs assertions")
    raw = json.loads(gzip.decompress((HERE / "native.json.gz").read_bytes()))
    results = {}
    for level, seed in OPENINGS:
        k = f"{level}/{seed}"
        arm = raw[k]
        sites = {int(h): r for h, r in arm["state"].items()}
        counts, cases = forecast(sites, arm["sink"])
        report = dict(counts=counts, retainedPairs=cases)
        expected = cases[:1]
        remote = [case for case in cases if case[2] not in case[:2]]
        if remote and remote[0] not in expected:
            expected.append(remote[0])
        assert len(arm["audits"]) == len(expected)
        report["audits"] = []
        for audit, (s, p, h, side) in zip(arm["audits"], expected):
            assert audit["launchers"] == [s, p]
            legs = inspect(sites, arm["sink"], s, p, audit["trials"])
            assert legs["sourceFirst"]["firstTerminal"]["ticket"][:2] == [h, side]
            report["audits"].append(dict(launchers=[s, p], flights=legs))
        results[k] = report
        print(k, counts["distinctLaunchers"], len(cases), flush=True)
    path = HERE / "results.json"
    text = json.dumps(results, separators=(",", ":")) + "\n"
    if args.record:
        path.write_text(text)
    else:
        assert path.read_text() == text
