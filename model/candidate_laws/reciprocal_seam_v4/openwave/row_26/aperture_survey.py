"""Two finite relay surveys on the original Level 202 guard preparations."""

import argparse
import json
from pathlib import Path

from . import nested_opening as source
from ....reciprocal_seam.openwave.row_28.clocked_waist_ambiguity import inventory, relay

OUT = Path(__file__).with_suffix(".json")
BASE = 1597170000
RINGS = (
    (3349, 3357, 3354, 3365, 3373, 3370),
    (3349, 3370, 3371, 3369, 3322, 3323, 3320, 308, 352, 328, 3348, 3351),
)


def mounted(radius):
    """Extract just the enrolled neighbours, slots and home loads for six renewals."""
    from ....reciprocal_seam.openwave.row_26.causal_stationarity.shared_birth_diamond import (
        ARCHIVE,
        enrolled_graph,
        mounted_rows,
    )

    records = mounted_rows(ARCHIVE, radius)
    graph = enrolled_graph(records)
    homes = set()
    for station in RINGS[1]:
        homes.update(inventory(BASE + station, graph, stop=6))
    rows = []
    for a in sorted(homes):
        peers = graph(a)
        slots = [peers[k] - BASE if k in peers else None for k in range(3)]
        rows.append([a - BASE, int(records(a)[1][0]), *slots])
    return rows


def replay(rows):
    full = source.read("rim_capacity/full-cut.json")
    loads = {i: v for i, v, *_ in rows}
    links = {
        i: {s: j for s, j in enumerate(peers) if j is not None} for i, _, *peers in rows
    }
    primaries = [i - BASE for i in full["owners"]]
    words = [r["opening"] for r in full["openings"]]
    assert words == list(map(list, source.admitted()))
    assert [loads[i] for i in primaries] in words
    for i, j in source.CONTACTS:
        assert primaries[j] in links[primaries[i]].values()
    reports = []
    for stations in RINGS:
        n = len(stations) // 2
        receipts = []
        for i, receiver in enumerate(stations):
            depths = inventory(receiver, links.__getitem__, stop=n)
            reference = None
            for word in words:
                home = loads | dict(zip(primaries, word, strict=True))
                heard = relay(
                    receiver,
                    depths,
                    lambda a: (None, [home[a]]),
                    links.__getitem__,
                    lambda a, b: 0,
                    stop=n,
                )[0]
                assert all(value == home[a] for a, (_, _, value) in heard.items())
                arrival = {a: (age, port) for a, (age, port, _) in heard.items()}
                if reference is None:
                    reference = arrival
                assert reference == arrival
            for d in (-1, 1):
                for k in range(1, n):
                    start = stations[(i + d * k) % (2 * n)]
                    age, slot = reference[start]
                    assert (
                        age == k
                        and links[receiver][slot] == stations[(i + d) % (2 * n)]
                    )
            assert reference[stations[i - n]][0] == n
            receipts.append([[*reference[a]] for a in stations])
        reports.append(dict(stations=list(stations), age_and_slot=receipts))
    # For an eight-step threshold the two full four-step receiver histories suffice.
    held = {}
    for receiver in (3354, 3359, 3320):
        depths = inventory(receiver, links.__getitem__, stop=4)
        heard = relay(
            receiver,
            depths,
            lambda a: (None, [loads[a]]),
            links.__getitem__,
            lambda a, b: 0,
            stop=4,
        )[0]
        held[receiver] = {a: t for a, (t, _, _) in heard.items()}
    overlaps = {}
    for receiver in (3354, 3359):
        both = sorted(held[receiver].keys() & held[3320].keys())
        assert both and all(held[receiver][a] == held[3320][a] == 4 for a in both)
        overlaps[str(receiver)] = both
    return dict(
        common_with_3320_through_four=overlaps,
        release=full["release"],
        manifests=full["manifests"],
        base=BASE,
        rows=rows,
        openings=len(words),
        surveys=reports,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mounted", action="store_true")
    if parser.parse_args().mounted:
        rows = mounted(3000)
        assert rows == mounted(7904)
    else:
        rows = json.loads(OUT.read_bytes())["rows"]
    output = replay(rows)
    print(json.dumps(output, separators=(",", ":")))
