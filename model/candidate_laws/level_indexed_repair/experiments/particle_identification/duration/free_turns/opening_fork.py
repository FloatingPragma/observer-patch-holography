"""Obtain the calibration entries and whole purchaser books from complete native runs."""

import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

import numpy as np

HERE = Path(__file__).resolve().parent
P = run_path(str(HERE / "acquire.py"))["P"]
from opening import prepare  # noqa: E402


def measure(level, seed, dose, reverse):
    mesh = prepare(level, seed=seed, stock=4)
    bank = P.Settlement(mesh).advance(reverse=reverse)
    assert bank.settled
    cuts = bank.credit + bank.debit
    assert np.all(bank.stock[mesh.active] == 1)
    words = {}
    for u in map(int, np.flatnonzero(mesh.active)):
        start = bank.words(u)
        grants = {u: dose}
        branch = P.advance_reserved(P.reserve(bank, grants), grants, reverse=reverse)
        assert not branch.remaining and branch.settled
        words[str(u)] = dict(prefix=start[:16].tobytes().hex(), last=int(start[-1]),
                             release=branch.words(u)[cuts[u]:].tobytes().hex())
    return dict(near=bank.near.tolist(), priority=bank.priority.tolist(), sink=mesh.sink,
                cuts=cuts.tolist(), dose=dose, books=words, tape=sha256(bank.tape.tobytes()).hexdigest())


def main(record):
    data = {}
    for level, seed in ((0, 1477), (1, 1477), (2, 1477), (2, 2026), (2, 4129)):
        dose = 3 if seed == 4129 else 2
        trial = measure(level, seed, dose, False)
        assert trial == measure(level, seed, dose, True)
        data[f"{level}/{seed}"] = trial
        print(level, seed, len(trial["books"]), flush=True)
    path = HERE / "opening.json.gz"
    if record:
        with path.open("xb") as writer:
            text = json.dumps(data, sort_keys=True, separators=(",", ":"))
            writer.write(gzip.compress(text.encode(), mtime=0))
    assert json.loads(gzip.decompress(path.read_bytes())) == data
    print(sha256(path.read_bytes()).hexdigest())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main(parser.parse_args().record)
