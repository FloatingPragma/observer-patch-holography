"""Acquire blind probe books and a separate sealed source key on one live bank."""

import argparse
import gzip
import json
from pathlib import Path
from random import Random
import runpy

HERE = Path(__file__).resolve().parent
native = runpy.run_path(str(HERE.parent / "acquire.py"))


def acquire():
    seed = 6252
    init = native["prepare"](0, seed=seed, placement=1, stock=4, reverse_priority=False)
    bank = native["Settlement"](init).advance()
    sites = set(range(38))
    assert (
        bank.settled
        and sum(init.active) == 38
        and all(init.active[:38])
        and (bank.stock[:38] == 1).all()
    )
    doors = [[38 if v == init.sink else int(v) for v in row] for row in bank.near[:38]]
    stored = json.loads(gzip.decompress((HERE.parent / "books.json.gz").read_bytes()))
    assert doors == stored["6200/standard"]["doors"]
    public = dict(doors=doors, priority=bank.priority[:38].tolist(), trials=[])
    sealed = dict(
        opening=native["books"](bank, [0] * 38),
        preparedHands=init.hand[:38].tolist(),
        trials=[],
    )
    order = [None, *range(38)]
    Random(seed).shuffle(order)
    distance = native["radius"](doors, sites)

    def scan():
        nonlocal bank
        flights, reported = [], set()
        while reported != sites:
            assert len(flights) < 3**distance
            bank, tape = native["funded"](bank, {26: 1})
            flights.append(tape)
            reported.update(native["reports"]([tape], sites, True))
        return flights

    for donor in order:
        before = scan()
        bank, source = native["funded"](bank, {} if donor is None else {donor: 1})
        after = scan()
        public["trials"].append(dict(before=before, after=after))
        sealed["trials"].append(dict(donor=donor, source=source))
    return public, sealed


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    for name, book in zip(("books", "sealed"), acquire(), strict=True):
        raw = json.dumps(book, sort_keys=True, separators=(",", ":")).encode()
        path = HERE / (name + ".json.gz")
        if args.record:
            with path.open("xb") as f:
                f.write(gzip.compress(raw, mtime=0))
        assert gzip.decompress(path.read_bytes()) == raw
    print("39 consecutive releases on one new native bank.")
