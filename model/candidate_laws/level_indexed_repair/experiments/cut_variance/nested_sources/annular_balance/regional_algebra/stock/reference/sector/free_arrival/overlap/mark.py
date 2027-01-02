"""Put a single acknowledgement at 42 and a closing mark at 17 on the same source runs."""

import argparse
from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path

import numpy as np

HERE = Path(__file__).resolve().parent
P = run_path(str(HERE / "forecast.py"))
load = P["load"]
READER = 6
REPORT = 42
CLOSE = 17


def survey(law, parent, mark, end, reverse):
    trial = law["reserve"](parent, [READER, CLOSE, CLOSE, CLOSE])
    trial.mask[REPORT] |= mark
    law["advance_reserved"](trial, [READER], reverse=reverse)
    assert trial.settled and (trial.stock[trial.a.active] == 1).all()
    free = law["paid_words"](parent, trial)
    limit = int(trial.credit[CLOSE] + trial.debit[CLOSE])
    trial.mask[CLOSE] |= end
    law["advance_reserved"](trial, [CLOSE] * 3, reverse=reverse)
    assert trial.settled
    words = law["paid_words"](parent, trial)
    assert (CLOSE, limit) in trial.funding_log
    # All three delimiter issues precede any further intake at 17.
    last = trial.words(CLOSE)[limit : limit + 3].tolist()
    assert sorted(x & 7 for x in last) == [0, 1, 2] and all(x >> 3 & end for x in last)
    return dict(free=free, reader=words[str(READER)], closing=bytes(last).hex())


def acquire(seed):
    law = run_path(str(P["CUT"] / "acquire.py"))
    opening = law["prepare"](202, seed=seed, stock=4, reverse_priority=True)
    warm = law["Settlement"](
        replace(opening, mask=opening.mask & np.uint8(28))
    ).advance()
    prior = load(HERE / f"prior-{seed}.json.gz")
    assert all(
        (int(prior[h], 16) & 231) == int(s, 16) for h, s in P["ledger"](warm).items()
    )
    rows = {}
    for key in sorted(load(P["FRESH"] / "books.json.gz")[str(seed)]["arms"]):
        mask, donor = map(int, key.split("/"))
        add = [h for i, h in enumerate((9, 4, 6)) if mask & (1 << i)]
        source = law["settle"](warm, [donor, *add])
        cases = {}
        for name, mark, end in (("signal", 1, 2), ("swap", 2, 1), ("silent", 0, 2)):
            cases[name] = survey(law, source, mark, end, False)
            assert cases[name] == survey(law, source, mark, end, True)
        rows[key] = dict(
            arms=cases,
            start=int(source.credit[READER]),
            source=law["paid_words"](warm, source),
        )
    return rows


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    result = {}
    for seed in (1524, 1525, 1520, 1522):
        result[str(seed)] = acquire(seed)
        print("Verified both orders", seed, flush=True)
    raw = json.dumps(result, sort_keys=True, separators=(",", ":")).encode()
    dest = HERE / "closed.json.gz"
    if args.record:
        dest.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(dest.read_bytes()) == raw
