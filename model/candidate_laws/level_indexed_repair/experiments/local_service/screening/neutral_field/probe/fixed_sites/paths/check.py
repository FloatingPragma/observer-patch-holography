"""Read only the eight probe windows for prediction. Open the source book to grade it."""
import argparse
import gzip
import json
import sys
from pathlib import Path
from collections import deque

sys.path.insert(0, str(Path(__file__).resolve().parent))
from panel import DEPTHS, HERE, PROBE, SOURCE, by_prefix, classify, menu, source_sign
from cycle import HELD, HISTORICAL

sys.path.insert(0, str(HERE.parents[1]))
from verify import contacts, inventory, signed


def measured_path(words, doors, priority):
    """Follow one surplus from its donor by matching both observers' next entries."""
    tapes = [deque(bytes.fromhex(w)) for w in words]
    u = PROBE
    path = bytearray()
    while u < len(doors):
        issue = tapes[u].popleft()
        side = issue % 8
        assert side < 3
        path.append(3 * u + side)
        v = doors[u][side]
        if v < len(doors):
            receipt = tapes[v].popleft()
            assert receipt % 8 == priority[v].index(u) + 3 and issue >> 3 == receipt >> 3
        u = v
    assert not any(tapes)
    return bytes(path)


def verify_opening(book, held):
    doors, priority = book["doors"], book["priority"]
    initial = book["preparedHands"].copy()
    cold = contacts(book["cold"], doors, priority, initial)
    assert all(4 + sum(row[3:]) - sum(row[:3]) == 1 for row in cold)
    traces = menu(doors, initial)
    scores, known, rivals = classify(traces)
    first_flights = by_prefix(traces, 1)
    remote = [doses for (flight,), doses in first_flights.items()
              if all(edge // 3 != SOURCE for edge in flight)]
    selected = {known} if known is not None else set()
    if rivals:
        selected.update(rivals[1])
    assert set(map(int, book["trials"])) == (selected if held else set())
    _, q, offsets = inventory(doors)
    assert signed(q[SOURCE]) == -1

    native = {}
    for key, trial in book["trials"].items():
        measured = tuple(measured_path(words, doors, priority) for words in trial["probes"])
        assert len(measured) == DEPTHS[-1]
        decoded = {}
        for k in DEPTHS:
            candidates = by_prefix(traces, k)[measured[:k]]
            assert candidates
            decoded[str(k)] = {
                "possibleSigns": sorted({source_sign(n) for n in candidates}),
                "candidateDoses": len(candidates),
            }

        # Open the withheld label and source-window books only after decoding.
        dose = int(key)
        after = initial.copy()
        rows = contacts(trial["source"], doors, priority, after)
        assert all(sum(row[:3]) - sum(row[3:]) == (dose if u == SOURCE else 0)
                   for u, row in enumerate(rows))
        sign = signed(sum(offsets[u][b] - offsets[u][a]
                          for u, (a, b) in enumerate(zip(initial, after))))
        assert sign == source_sign(dose) and measured == traces[dose]
        native[key] = {
            "sourceOnlySign": sign, "decoded": decoded,
            "firstFlightDirectedSides": list(measured[0]),
            "firstFlightVisitsSource": any(edge // 3 == SOURCE for edge in measured[0]),
            "flightLengths": list(map(len, measured)),
        }
    return {
        "scores": scores, "firstFlightWitness": known,
        "ambiguousWitness": {"flights": rivals[0], "doses": list(rivals[1])} if rivals else None,
        "firstFlightsAvoidingSource": {
            "totalDoses": sum(len(v) for v in remote),
            "uniqueSignDoses": sum(len(v) for v in remote if len({source_sign(n) for n in v}) == 1),
        },
        "native": native,
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    books = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    assert set(books) == {f"{s}/{p}" for s in HISTORICAL + HELD for p in ("standard", "reversed")}
    result = {k: verify_opening(v, int(k.split("/")[0]) in HELD) for k, v in books.items()}
    report = json.dumps(result, indent=2) + "\n"
    target = HERE / "readings.json"
    if args.record:
        target.write_text(report)
    assert target.read_text() == report
    print(f"{len(result)} enumerated dose menus and {sum(len(v['native']) for v in result.values())} native preparations verified.")
