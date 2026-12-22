"""Measure necessary relay opportunities in genuine signed excursions, never flight times."""

from collections import Counter, defaultdict
import json
from pathlib import Path

import numpy as np

from ..ranging import packet
from ..transverse_area import paths

HERE = Path(__file__).parent


def steps(words, peers):
    """Active close t to t+1. Reject every like encounter and cancellation."""
    for t in range(1, len(words)):
        w, lab = words[t], peers[t]
        for origin in np.flatnonzero(w[:, 0] // 27 != 1).tolist():
            route = paths.launch(w, lab, t, origin)
            if isinstance(route, str):
                if route == "wait":
                    if not np.all(w[origin] == w[origin, 0]) or w[origin, 0] not in (
                        10,
                        70,
                    ):
                        raise ValueError("wrong hold")
                    yield (t, origin), (origin, False)
                continue
            dest = route[2][-1]
            if paths.arrive(w, lab, t, dest) != route:
                raise ValueError("reverse trace")
            yield (t, origin), (dest, True)


def excursions(links):
    """A single distinct home must appear at an intervening close."""
    for (t, origin), (dest, moved) in links.items():
        if dest == origin:
            continue
        if not moved:
            raise ValueError("unmarked departure")
        seen, held = set(), set()
        label = t + 1
        while (label, dest) in links:
            seen.add(dest)
            nxt, transfer = links[label, dest]
            if not transfer:
                held.add(dest)
            label += 1
            if nxt == origin:
                yield origin, t, label, seen, held
                break
            dest = nxt


def panel(rows, count):
    groups = defaultdict(list)
    for origin, relays in rows:
        if relays:
            groups[origin].append(relays)

    def station(trips):
        eligible = Counter(h for relays in trips for h in relays)
        paired = Counter(h for relays in trips if len(relays) > 1 for h in relays)
        return dict(
            trips=len(trips),
            pairs=sum(len(s) > 1 for s in trips),
            relays=sum(n >= 5 and paired[h] >= 4 for h, n in eligible.items()),
        )

    homes = [station(groups[h]) for h in range(count)]
    busiest = max(range(count), key=lambda h: homes[h]["trips"])
    visits = Counter(h for relays in groups[busiest] for h in relays)
    return dict(
        total=sum(row["trips"] for row in homes),
        home_0=homes[0],
        busiest=dict(
            home=busiest,
            **homes[busiest],
            most_visits=[
                list(x) for x in sorted(visits.items(), key=lambda x: (-x[1], x[0]))[:5]
            ],
        ),
        maxima={name: max(row[name] for row in homes) for name in homes[0]},
        at_least_15=sum(row["trips"] >= 15 for row in homes),
        pass_necessary=[
            h
            for h, row in enumerate(homes)
            if row["trips"] >= 15 and row["pairs"] >= 10 and row["relays"] >= 5
        ],
    )


def one(key):
    words, peers, *_ = packet.read(key)
    links = dict(steps(words, peers))
    trips = list(excursions(links))
    result = {}
    for i, name in [(3, "close"), (4, "extra_write")]:
        result[name] = panel(((row[0], row[i]) for row in trips), words.shape[1])
    return dict(writes=len(words), confirmed_steps=len(links), **result)


def report():
    return dict(
        packets=packet.archive.digest(packet.VIEW / "hashes.json"),
        starts={key: one(key) for key in packet.keys()},
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1))
