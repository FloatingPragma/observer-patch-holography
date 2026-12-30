"""Replay the same six-grant releases after a separate one-grant purchase."""

import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
S = run_path(str(HERE / "source_race.py"))
BUYERS = (27, 44, 69, 96, 46, 71)
EXTRA = (307, 313, 115, 127, 268, 229, 67)


def purchase(account, who, amount, reverse):
    cut = int(account.credit[who]+account.debit[who])
    bank, books, grants = S["spend"](account, {who: amount}, reverse)
    assert bank.settled and grants == {str(who): amount}
    assert bank.funding_log[who, cut][-1] == amount
    return bank, dict(purchase=[who, cut, amount], books=books)


def acquire():
    old = json.loads(gzip.decompress((HERE / "range_pulses.json.gz").read_bytes()))
    source = json.loads(gzip.decompress((S["OLD"] / "books.json.gz").read_bytes()))
    runs = []
    for bank, reverse in S["openings"]():
        post, row = purchase(bank, 27, 1, reverse)
        assert row["books"] == source["source"]
        for u in BUYERS:
            _, row = purchase(post, u, 6, reverse)
            assert row == old["panels"]["6"][str(u)]
        cases = {}
        for z in EXTRA:
            changed, prior = purchase(post, z, 1, reverse)
            trials = {str(u): purchase(changed, u, 6, reverse)[1] for u in BUYERS}
            cases[str(z)] = dict(prior=prior, trials=trials)
        seen = {u for case in cases.values() for row in [case["prior"], *case["trials"].values()]
                for u in row["books"]}
        chart = {u: [post.near[int(u)].tolist(), post.priority[int(u)].tolist()] for u in seen}
        runs.append(dict(cases=cases, chart=chart, sink=post.a.sink))
    assert len(runs) == 2 and runs[0] == runs[1]
    return runs[0]


def main(record):
    path = HERE / "remote.json.gz"
    data = acquire()
    if record:
        with path.open("xb") as writer:
            text = json.dumps(data, sort_keys=True, separators=(",", ":"))
            writer.write(gzip.compress(text.encode(), mtime=0))
    assert json.loads(gzip.decompress(path.read_bytes())) == data
    print(sha256(path.read_bytes()).hexdigest())


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    main(parser.parse_args().record)
