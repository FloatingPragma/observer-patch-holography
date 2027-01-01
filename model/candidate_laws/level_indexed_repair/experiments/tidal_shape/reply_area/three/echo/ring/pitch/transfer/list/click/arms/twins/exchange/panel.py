"""Both source pairs, all preparations, both sponsor starts."""

from gzip import decompress
from hashlib import sha256
import json
from itertools import product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
C = run_path(str(HERE.parent / "check.py"))
IDS = C["IDS"]
P = C["P"]
PAIRS = ((21, 38), (10, 3))


def openings(pair):
    for pos in product(range(3), repeat=4):
        it = iter(pos)
        yield tuple(
            P["NEAR"][i].index(42)
            if u in pair
            else next(it)
            if u in IDS[1:7]
            else P["FIRST"][i]
            for i, u in enumerate(IDS)
        )


def deposits(pair):
    return (), pair[:1], pair[1:], pair, (pair[0],) * 3


SHA = "5943d7e8938c75f4998db34dca99bb8ac7a0ae62fc378d73234d60e9e525f73e"


def records():
    data = decompress((HERE / "books.json.gz").read_bytes())
    assert sha256(data).hexdigest() == SHA
    return json.loads(data)


def outside(pair):
    # Home sponsor, near relay, far relay, opposite arm, far sponsor
    return (19, 8, 23, 10, 3, 40) if pair == PAIRS[0] else (40, 23, 8, 21, 38, 19)


def external(pair, b, f):
    a = outside(pair)
    return tuple(b[IDS.index(u)] for u in a) + tuple(
        map(tuple, f[::-1] if a[0] == 19 else f)
    )


def singles():
    trial = {}
    for pr, pair, hand, prep, init, bills, tests in records():
        if prep not in (1, 2):
            continue
        for first, (raw, r) in zip((40, 19), tests, strict=True):
            key = pr, tuple(pair), tuple(hand), first
            trial.setdefault(key, []).append(external(tuple(pair), raw, r))
    assert len(trial) == 648
    return sorted(k for k, (a, b) in trial.items() if a == b)
