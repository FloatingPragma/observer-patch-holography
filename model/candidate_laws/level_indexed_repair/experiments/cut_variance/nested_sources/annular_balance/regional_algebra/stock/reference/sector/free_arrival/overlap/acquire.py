"""Reacquire native free journeys from the four parity panels, with no signal relay."""

import argparse
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
FRESH = HERE.parents[3] / "parity/fresh"
PILOT = run_path(str(HERE.parent / "acquire.py"))
CUT = PILOT["CUT"]
load = run_path(str(HERE.parent / "read.py"))["load"]
SEEDS = (1520, 1522, 1524, 1525)


def acquire(seed):
    law = run_path(str(CUT / "acquire.py"))
    archive = load(FRESH / "books.json.gz")[str(seed)]
    warm = run_path(str(FRESH / "acquire.py"))["warm_archive"]
    spec = json.loads((FRESH / "warm-manifest.json").read_bytes())[str(seed)]
    geometry = load(CUT / "books-202-1500.json.gz")
    homes = sorted(map(int, geometry["sites"]))
    earlier = load(HERE.parent / "books.json.gz")
    bank = law["Settlement"](
        law["prepare"](202, seed=seed, stock=4, reverse_priority=True)
    ).advance()
    assert bank.settled and (bank.stock[bank.a.active] == 1).all()
    assert warm(bank, homes, spec, None, False) == archive["warm"]
    assert run_path(str(HERE / "forecast.py"))["ledger"](bank) == load(
        HERE / f"prior-{seed}.json.gz"
    )
    assert geometry["sink"] == bank.a.sink
    for h in homes:
        assert bank.near[h].tolist() == geometry["sites"][str(h)]["near"]
        assert bank.priority[h].tolist() == geometry["sites"][str(h)]["priority"]
    unique = {}
    panels = {}
    for key, row in archive["arms"].items():
        mask, donor = map(int, key.split("/"))
        add = [h for i, h in enumerate((9, 4, 6)) if mask & (1 << i)]
        source = law["settle"](bank, [donor, *add])
        assert law["paid_words"](bank, source) == row["source"]
        old = (
            earlier["sources"][str(add[0])]
            if seed == 1525 and donor == 3 and len(add) == 1
            else None
        )
        roster = {}
        for caller in earlier["markers"]:
            train = PILOT["train"](law, source, caller, False)
            assert train == PILOT["train"](law, source, caller, True)
            if old is not None:
                assert old["trials"][str(caller)] == train
            ids = []
            for word in train:
                pattern = tuple(sorted(word.items()))
                ids.append(unique.setdefault(pattern, len(unique)))
            roster[str(caller)] = ids
        panels[key] = roster
        print(seed, key, len(unique), flush=True)
    return dict(panels=panels, books=list(map(dict, unique)))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    parser.add_argument("--seed", type=int, choices=SEEDS)
    options = parser.parse_args()
    for seed in SEEDS if options.seed is None else (options.seed,):
        dest = HERE / f"{seed}.json.gz"
        raw = json.dumps(acquire(seed), sort_keys=True, separators=(",", ":")).encode()
        if options.record:
            dest.write_bytes(gzip.compress(raw, mtime=0))
        assert gzip.decompress(dest.read_bytes()) == raw
        print("Verified", seed, flush=True)
