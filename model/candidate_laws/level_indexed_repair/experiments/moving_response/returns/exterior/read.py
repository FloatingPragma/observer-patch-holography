"""Measure a source parity from exterior ticket changes when a free unit reaches a receiver."""

from collections import Counter, deque
import argparse
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
parent = runpy.run_path(str(HERE.parent / "read.py"))
ARCHIVE = parent["ARCHIVE"]


def distances(doors, origin):
    found = {origin: 0}
    waiting = deque([origin])
    while waiting:
        u = waiting.popleft()
        for v in doors[u]:
            if v < len(doors) and v not in found:
                found[v] = found[u] + 1
                waiting.append(v)
    assert len(found) == len(doors)
    return found


def settings(doors):
    """Select by the calibrated contacts only, before using any of the flights."""
    n = len(doors)
    words = parent["METER"]["parity_basis"](doors)["siteSignatures"]
    distance = [distances(doors, u) for u in range(n)]
    result = {}
    for mask in range(1 << 10):
        q = [(w & mask).bit_count() % 2 for w in words] + [0]
        if not all(q[u] for u in (22, 28, 26, 30)):
            continue
        active = [u for u, row in enumerate(doors) if any(q[u] != q[v] for v in row)]
        for target in range(n):
            near = min(distance[target][u] for u in active)
            if near >= 3:
                assert target not in result and near == 3
                offsets = [
                    [0, (q[u] - q[a]) % 2, (2 * q[u] - q[a] - q[b]) % 2]
                    for u, (a, b, c) in enumerate(doors)
                ]
                assert all(
                    (offsets[u][(s + 1) % 3] - offsets[u][s] + q[v] - q[u]) % 2 == 0
                    for u, row in enumerate(doors)
                    for s, v in enumerate(row)
                )
                result[target] = (mask, q, active, offsets)
    assert len(result) == 5
    return result


def survey(doors, initial, paths):
    config = settings(doors)
    tally = {t: Counter() for t in config}
    sample = {}
    for source, steps in sorted(paths.items()):
        hands = initial.copy()
        for hop, (u, v, side) in enumerate(steps, 1):
            assert hands[u] == side
            hands[u] = (side + 1) % 3
            if v not in config or v == source:
                continue
            mask, q, active, offsets = config[v]
            changes = [
                s for s in active if offsets[s][hands[s]] != offsets[s][initial[s]]
            ]
            # Current holding is at the announced receiver. No grant address
            # enters the forecast, and only exterior paid sides enter the tally.
            forecast = (q[v] + len(changes)) % 2
            assert forecast == q[source]
            tally[v]["receipts"] += 1
            tally[v]["odd"] += forecast
            tally[v]["nonzeroExterior"] += len(changes) % 2
            if changes and str(v) not in sample:
                sample[str(v)] = dict(
                    source=source,
                    hop=hop,
                    sourceParity=forecast,
                    receiverStockParity=q[v],
                    changedExteriorContributions=changes,
                )
    return dict(
        calibration={
            str(t): dict(mask=m, stockParity=q[t], exteriorReporters=a)
            for t, (m, q, a, _) in sorted(config.items())
        },
        byReceiver={str(t): dict(sorted(x.items())) for t, x in sorted(tally.items())},
        examples=sample,
    )


def read():
    opening = parent["load"](ARCHIVE / "opening.json.gz")["coldBooks"]
    rays = parent["load"](ARCHIVE / "flights.json.gz")["rays"]
    n = len(opening)
    doors = [[min(v, n) for v in opening[str(u)]["neighbours"]] for u in range(n)]
    initial = [opening[str(u)]["state"]["hand"] for u in range(n)]
    paths = {
        int(s): [(e["sender"], min(n, e["peer"]), e["door"]) for e in es]
        for s, es in rays.items()
    }
    data = {"archive": survey(doors, initial, paths), "held": {}}
    for key, b in parent["load"](HERE.parent / "books.json.gz").items():
        init = b["openingHands"].copy()
        parent["CONTACTS"](b["cold"], b["doors"], b["intake"], init)
        paths = {
            s: parent["flight"](words, s, b["doors"], b["intake"], init)[0]
            for s, words in enumerate(b["flights"])
        }
        data["held"][key] = survey(b["doors"], init, paths)
    return data


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    data = json.dumps(read(), indent=2) + "\n"
    path = HERE / "readings.json"
    if args.record:
        path.write_text(data)
    assert data == path.read_text()
    print(
        "Verified the five exterior parity measurements on 37 archived flights and 304 held releases."
    )
