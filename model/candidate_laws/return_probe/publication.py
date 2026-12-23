"""Cross-check complete release on the book at home 3. No access to private draws."""

from argparse import ArgumentParser
import gzip
from hashlib import sha256
import json
from math import log
from pathlib import Path

from scipy.stats import binomtest

from ..return_vote import law, run
from . import hardware, read, release


def local(doc, code, home=3):
    book = {}
    for _, additions in doc["journal"][str(home)]:
        for key, index in additions:
            a, b = doc["slots"][index]
            if tuple(key) in book or a != b:
                raise ValueError("unmatched or repeated report")
            book[tuple(key)] = code[tuple(map(tuple, a))]
    return book


def grade(root):
    _, desk = law.issue(next(run.screens()))
    plans = hardware.layout(desk)
    raw = (root / "manifest.json").read_bytes()
    sealed = json.loads(raw)
    if set(sealed) != {str(i) for i in release.SEEDS}:
        raise ValueError("unexpected sample")
    code = run.calibration()
    counts = {(0, 1): [0, 0], (0, -1): [0, 0], (1, 1): [0, 0]}
    for seed in release.SEEDS:
        books = {}
        for arm in release.ARMS:
            payload = gzip.decompress((root / arm / f"{seed}.json.gz").read_bytes())
            if sha256(payload).hexdigest() != sealed[str(seed)][arm]:
                raise ValueError("manifest mismatch")
            books[arm] = local(json.loads(payload), code)
            if set(books[arm]) != set(desk):
                raise ValueError("incomplete book")
        public = books["public"]
        for _, _, address, neighbour in plans.values():
            answer = public[address]
            if answer != books["witness"][address]:
                raise ValueError("answer changed on release")
            counts[answer][0] += 1
            counts[answer][1] += int(
                read.direction(answer) == read.direction(public[neighbour])
            )
    outcomes = []
    for answer, (n, k) in counts.items():
        p, q = 7 / 41, 1 / 12
        gain = k * log(p / q) + (n - k) * log((1 - p) / (1 - q))
        outcomes.append(
            dict(
                word=answer,
                trials=n,
                equal=k,
                log_ratio=gain,
                tail=binomtest(k, n, p).pvalue if n else None,
            )
        )
    return dict(
        manifest=sha256(raw).hexdigest(),
        seeds=len(release.SEEDS),
        home=3,
        groups=outcomes,
    )


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("root", type=Path)
    opt = cli.parse_args()
    print(json.dumps(grade(opt.root), indent=2, allow_nan=False))
