"""Acquire source-dependent side-contact payments in the existing pilot guide."""

import argparse
import gzip
from itertools import product
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "side_contact"))
import measure as apparatus

turns = apparatus.turns
SOURCE = 33358336


def samples(width, tagged=False):
    reporters = set(apparatus.SUPPORT)
    for u in apparatus.SUPPORT:
        reporters.update(
            v for v in turns.sphere.chart(u) if not turns.sphere.drain(v // 2)
        )
    assert len(reporters) == 85
    all_rows = []
    rosters = [{}, {}]
    for priority, contact in product((0, 1), repeat=2):
        opening, ids = apparatus.opening(width, priority, contact, reporters)
        roster = rosters[priority]
        for a, b, x, y in product((0, 1), repeat=4):
            setup = [
                turns.FORKS[0] if a else turns.ARMS[0][1],
                turns.FORKS[1] if b else turns.TASKS[0],
                turns.PAYERS[0][x],
                turns.PAYERS[1][y],
            ]
            ready, setting = turns.stage(opening, ids, setup, roster)
            for source in [None, *(s for s, _ in turns.SOURCES)]:
                modes = ["probe", "omitted"]
                if source is not None:
                    modes.append("before")
                if x == y == 0:
                    modes.append("bystander")
                if tagged:
                    modes = ["probe"]
                for mode in modes:
                    scientific = [] if source is None else [source]
                    probe = dict(
                        probe=[SOURCE],
                        before=[SOURCE],
                        omitted=[],
                        bystander=[turns.PAYERS[0][0]],
                    )[mode]
                    steps = [("science", scientific), ("probe", probe)]
                    if mode == "before":
                        steps.reverse()
                    steps.extend(
                        [("pilot", [apparatus.PILOT[0]]), ("closing", turns.CLOSERS)]
                    )
                    bank = ready
                    books = {}
                    for label, grants in steps:
                        if tagged and label == "probe":
                            assert not int(bank.mask[ids[SOURCE]]) & 1
                            bank.mask[ids[SOURCE]] |= 1
                        bank, books[label] = turns.stage(bank, ids, grants, roster)
                    all_rows.append(
                        dict(
                            priority=priority,
                            contact=contact,
                            turns=[a, b],
                            bystanders=[x, y],
                            source=source,
                            mode=mode,
                            setup=setting,
                            steps=books,
                        )
                    )
    return dict(rosters=rosters, exposures=all_rows)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    cli.add_argument(
        "--tagged",
        action="store_true",
        help="Mark the fixed post-flight probe identically in every arm.",
    )
    args = cli.parse_args()
    if not __debug__:
        cli.error("Verification requires assertions")
    data = samples(7, args.tagged)
    assert data == samples(10, args.tagged)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    out = HERE / ("tagged-books.json.gz" if args.tagged else "books.json.gz")
    if args.record:
        out.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(out.read_bytes()) == raw
    print(len(data["exposures"]), "recorded preparations agree on widths 7 and 10")
