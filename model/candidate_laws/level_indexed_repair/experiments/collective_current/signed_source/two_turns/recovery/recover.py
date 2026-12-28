"""Price one witnessed native task after physically collecting the three outlets."""

import argparse
from dataclasses import replace
import gzip
from itertools import combinations
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "side_contact"))
import measure as side

turns = side.turns
METER = 33364068
PAYEE = 33363979
LEADS = (
    (33363981, 33363982, 33363979, METER),
    (
        33363989,
        33363990,
        33363985,
        33364080,
        33364087,
        33364084,
        33364091,
        33364094,
        33364093,
        METER,
    ),
    (
        33360900,
        33360925,
        33360926,
        33360923,
        33360916,
        33360919,
        33360912,
        33363977,
        33364064,
        33364071,
        METER,
    ),
)
CATCH = tuple(path[0] for path in LEADS)


def opening(width, priority, contact, reporters):
    interiors = [u for path in LEADS for u in path[1:-1]]
    assert len(set(interiors)) == len(interiors)
    base, ids = side.opening(width, priority, contact, set(reporters) | set(interiors))
    hand = base.a.hand.copy()
    assert all(base.stock[ids[u]] == 0 for u in (*CATCH, METER))
    for path in (*LEADS, (METER, PAYEE)):
        for u, v in zip(path, path[1:]):
            door = turns.sphere.chart(u).index(v)
            assert base.a.near[ids[u], door] == ids[v]
            hand[ids[u]] = door
    return turns.sphere.Settlement(replace(base.a, hand=hand)).advance(), ids


def price(bank, ids, roster):
    # Same funding for all three capture tests, including the blank.
    assert bank.debit[ids[METER]] == bank.credit[ids[METER]] == 0
    bank, collect = turns.stage(bank, ids, CATCH, roster)
    topups = []
    while bank.debit[ids[METER]] == 0:
        assert len(topups) < 2
        bank, words = turns.stage(bank, ids, [METER], roster)
        topups.append(words)
    return dict(collect=collect, topups=topups)


def grants(mode, source):
    pilot = side.PILOT[0]
    schedules = {
        "blank": [[]],
        "pilot": [[pilot]],
        "task0": [[turns.TASKS[0]]],
        "task1": [[turns.TASKS[1]]],
        "science": [[source]],
        "joint": [[source, pilot]],
        "scienceFirst": [[source], [pilot]],
        "pilotFirst": [[pilot], [source]],
    }
    return schedules[mode]


def run(width):
    with gzip.open(HERE.parent / "side_contact/books.json.gz") as stream:
        original = json.load(stream)
    openings, ready, trials, standards = {}, {}, [], []
    rosters = [{}, {}]
    for row in original["exposures"]:
        p, c, r = row["priority"], row["contact"], row["right"]
        x, y = row["bystanders"]
        if (p, c) not in openings:
            openings[p, c] = opening(width, p, c, original["reporters"])
        base, ids = openings[p, c]
        if (p, c, r, x, y) not in ready:
            setting = (
                turns.ARMS[0][1],
                turns.FORKS[1] if r else turns.TASKS[0],
                turns.PAYERS[0][x],
                turns.PAYERS[1][y],
            )
            ready[p, c, r, x, y] = turns.stage(base, ids, setting, rosters[p])
        bank, setup = ready[p, c, r, x, y]
        assert setup == row["setup"]
        phases = grants(row["mode"], row["source"])
        assert len(phases) == len(row["science"])
        for funding, prior in zip(phases, row["science"]):
            bank, science = turns.stage(bank, ids, funding, rosters[p])
            assert science == prior
        prices = price(bank, ids, rosters[p])
        trials.append(
            dict(
                menu={
                    key: row[key]
                    for key in (
                        "priority",
                        "contact",
                        "right",
                        "bystanders",
                        "mode",
                        "source",
                    )
                },
                **prices,
            )
        )
        if row["mode"] == "blank" and not any((c, r, x, y)):
            for n in range(4):
                for chosen in combinations(CATCH, n):
                    direct, deposits = turns.stage(bank, ids, chosen, rosters[p])
                    assert deposits == {}
                    standards.append(
                        dict(
                            priority=p,
                            deposits=chosen,
                            **price(direct, ids, rosters[p]),
                        )
                    )
    return dict(rosters=rosters, standards=standards, trials=trials)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions for verification.")
    data = run(7)
    assert run(10) == data
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    target = HERE / "books.json.gz"
    if args.record and not target.exists():
        target.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(target.read_bytes()) == raw
    print(
        f"{len(data['trials'])} flights and {len(data['standards'])} standards agree on both collars."
    )
