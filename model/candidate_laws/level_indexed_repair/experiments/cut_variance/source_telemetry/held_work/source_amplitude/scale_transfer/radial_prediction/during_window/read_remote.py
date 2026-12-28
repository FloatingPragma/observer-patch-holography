"""Pair four actual remote launches, their source cut readings and the final work."""

from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as Q
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
lib = run_path(str(HERE / "remote.py"))
read, get_source = lib["read"], lib["get_source"]
callers = (13, 41, 43, 89)


def frequencies(pairs):
    a, b = (Counter(values) for values in zip(*pairs, strict=True))
    return str(Q(sum(abs(a[h] - b[h]) for h in a.keys() | b.keys()), 32))


def measure(start, early, raw, cuts, gates):
    middle = read["after_source"](start, early)
    paid, _ = read["payments"](start, early)
    probe = read["book"](raw["probes"])
    flow, tickets = read["payments"](middle, probe)
    assert len(tickets) == 4 and {ticket[0][0] for ticket in tickets} == set(callers)
    marks = dict(raw["openingMarks"])
    assert all(marks[h] == middle[h]["debit"] + middle[h]["credit"] for h in callers)
    for ticket, src, dst in tickets:
        h, port, number = ticket
        assert src[1] == marks[h] + 1 and src[2] == middle[h]["credit"]
        assert dst[0] == middle[h]["near"][port]
        assert number == middle[h]["sent"][port] + 1
    by_home = {ticket[0]: ticket[1] for ticket, _, _ in tickets}
    phases = tuple((by_home[h] - start[h]["hand"]) % 3 for h in callers)
    feeds = tuple(sum((w & 7) < 3 for w in early.get(h, b"")) % 3 for h in callers)
    assert phases == feeds
    after = read["after_source"](middle, probe)
    late = read["book"](raw["late"])
    later, _ = read["payments"](after, late)
    z7, z8 = [
        Q(read["side_flux"](paid, rim) - read["side_flux"](later, rim), 2)
        for _, rim in cuts[7:9]
    ]
    stop = read["after_source"](after, late)
    captures = read["inventory"](paid + later, gates)
    assert captures.total() == 12
    read["worked"](stop, raw["tasks"], captures)
    return phases, tuple(by_home[h] for h in callers), z7, z8, tickets


def check(fresh):
    archive = read["load"](HERE / "remote-books.json.gz")
    earlier = {
        **read["load"](HERE / "books.json.gz"),
        **read["load"](HERE / "held-books.json.gz"),
    }
    if fresh:
        extra = read["load"](HERE / "fresh-remote-books.json.gz")
        archive, earlier = extra["books"], extra["early"]
    forecast = json.loads((HERE / "remote-forecast.json").read_text())
    data = {}
    for seed in (1504, 1505) if fresh else (1499, 1500, 1501, 1502, 1503):
        source = extra["sources"][str(seed)] if fresh else get_source(seed)
        cold = {int(h): v for h, v in source["sites"].items()}
        (sink,) = {v for state in cold.values() for v in state["near"] if v not in cold}
        cuts = list(read["rims"](cold, sink))[:9]
        gates = {v for _, v in cuts[8][1]}
        signatures = []
        exemplar = {}
        count = Counter()
        for m in range(16):
            start = read["after_source"](
                cold, read["book"](source["modes"]["location"]["runs"][str(m)]["words"])
            )
            responses = []
            for mode in ("balanced", "opposed"):
                early = read["book"](
                    earlier[f"{seed}/{m}/{mode}/during"]["tapes"]["early"]
                )
                raw = archive[f"{seed}/{m}/{mode}"]
                phases, ports, z7, z8, tickets = measure(start, early, raw, cuts, gates)
                assert z7 == 2 - m.bit_count() and z8 == (
                    z7 if mode == "balanced" else -z7
                )
                responses.append((phases, ports))
                if seed == 1500 and m in (0, 3):
                    exemplar.setdefault(str(m), {})[mode] = dict(
                        cutSeven=str(z7),
                        cutEight=str(z8),
                        probes=tickets,
                        turns=list(phases),
                    )
            signatures.append(responses)
            for i, h in enumerate(callers):
                count[h] += responses[0][0][i] != responses[1][0][i]
        remote = [m for m, (a, b) in enumerate(signatures) if a != b]
        if not fresh:
            assert remote == forecast["coverChanges"][str(seed)]
            assert count[43] == len(forecast["bestChanges"][str(seed)])
        pairs = [[x[0] for x in p] for p in signatures]
        absolute = [[x[1] for x in p] for p in signatures]
        data[str(seed)] = dict(
            pairedTurns={str(h): count[h] for h in callers},
            pairedAny=len(remote),
            jointTurnTV=frequencies(pairs),
            jointPortTV=frequencies(absolute),
            turnTVAt43=frequencies([[a[2], b[2]] for a, b in pairs]),
            witnesses=exemplar,
            measuredPhasePairs=pairs,
        )
    return data


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    parser.add_argument("--fresh", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Assertions required")
    raw = json.dumps(check(args.fresh), indent=2) + "\n"
    dest = HERE / (
        "fresh-remote-readings.json" if args.fresh else "remote-readings.json"
    )
    if args.record:
        dest.write_text(raw)
    assert raw == dest.read_text()
    print(
        "The remote probe tickets, source currents and twelve paid loads on each preparation verified."
    )
