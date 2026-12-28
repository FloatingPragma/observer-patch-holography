"""Score all tickets and the emitter-local burst, using the standard library."""

from collections import Counter
import gzip
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
decode_tickets = runpy.run_path(str(HERE.parent / "exchange" / "read.py"))["decode"]

E = 1285
OUTPUTS = (1301, 1311)
SEEDS = (1666, 1308)


def strip_marks(books):
    return {u: bytes(w % 8 for w in bytes.fromhex(tape)) for u, tape in books.items()}


def early_issues(local, credit):
    return [
        (peer, tag)
        for incoming, peer, tag, stamp, _ in local
        if not incoming and stamp == credit
    ]


def main():
    data = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    doors = {int(u): row for u, row in data["doors"].items()}
    shots = data["shots"]
    assert len(shots) == 52

    def read(door, seed, protocol, tag):
        shot = shots[f"{door}/{seed}/{protocol}/{tag}"]
        unmarked = shots[f"{door}/{seed}/{protocol}/0"]
        assert strip_marks(shot["books"]) == strip_marks(unmarked["books"])
        by_site, collected, directed = decode_tickets(shot["books"], doors, 653)
        counts = Counter(row["gate"] for row in collected)
        assert sum(counts.values()) == shot["cuts"][-1][0]
        return by_site.get(E, []), counts, directed

    for door, source_output in enumerate(OUTPUTS):
        for seed_index, seed in enumerate(SEEDS):
            selected = OUTPUTS[seed_index]
            other = OUTPUTS[1 - seed_index]
            ready_pair = [doors[E][door], doors[E][(door + 1) % 3]]
            for tag in (0, 1):
                dark, dark_counts, _ = read(door, seed, "dark", tag)
                assert not dark and not dark_counts
                spontaneous, baseline, _ = read(door, seed, "emitter", tag)
                assert baseline == Counter([source_output])
                assert early_issues(spontaneous, 0) == [(ready_pair[0], 0)]
                assert not spontaneous[0][0]
                seed_only, solo, _ = read(door, seed, "seed", tag)
                assert solo == Counter([selected])
                assert seed_only[0][:4] == (True, seed, tag, 1)
                assert early_issues(seed_only, 1) == [(ready_pair[0], tag)]
                together, observed, directed = read(door, seed, "together", tag)
                assert observed == Counter(OUTPUTS)
                assert observed - solo == Counter([other]) and not (solo - observed)
                assert together[0][:4] == (True, seed, tag, 1)
                assert early_issues(together, 1) == [(v, tag) for v in ready_pair]
                assert [row[0] for row in together[:3]] == [True, False, False]
                for order in ("seed-first", "source-first"):
                    serial, counts, payments = read(door, seed, order, tag)
                    assert counts == observed and payments == directed
                    assert shots[f"{door}/{seed}/{order}/{tag}"]["cuts"][0][0] == 1
                    assert serial[0][0] == (order == "seed-first")
                    if order == "seed-first":
                        assert (serial == together) == (door == 0 and seed == 1666)
        for output, standard in zip(OUTPUTS, ("left-standard", "right-standard")):
            _, counts, _ = read(door, SEEDS[0], standard, 0)
            assert counts[output] == 3 and sum(counts.values()) == 4

    print("52 trials. Both incident ports triggered two issues on emitter credit 1.")
    print("Same-mode doubles 0/4. Extra count at the opposite port 4/4.")


if __name__ == "__main__":
    main()
