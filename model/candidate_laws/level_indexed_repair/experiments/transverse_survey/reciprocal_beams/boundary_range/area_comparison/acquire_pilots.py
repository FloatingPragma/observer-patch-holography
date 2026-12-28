"""Pay one local pilot before or after the possible distal return on each arm."""

from argparse import ArgumentParser
from array import array
from collections import Counter
import gzip
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))
from acquire_beams import (  # noqa: E402
    Settlement,
    advance_reserved,
    archive,
    checkpoint,
    grants,
    pay,
    prepare,
    reserve,
    settle,
    since,
)

CALLER = 47
FAR = {26: 13, 30: 51}
N = 15


def collect(source, early):
    bank = reserve(source, {CALLER: 3 * N, 26: N, 30: N})
    initial = checkpoint(bank)
    advance_reserved(bank, {CALLER: 3 * N}, limit=0)
    targets = {h: list(map(int, bank.near[h])) for h in (CALLER, 26, 30, 13, 51)}
    pilots = Counter()
    marks = []

    def emit(h):
        dest = targets[h][int(bank.hand[h])]
        pay(bank, array("i", [h]))
        return dest

    def pilot(h):
        assert int(bank.stock[h]) == 1
        advance_reserved(bank, {h: 1}, limit=0)
        v = int(bank.credit[h] + bank.debit[h])
        assert bank.funding_log[h, v][-1] == 1
        marks.append([h, v])
        pilots[h] += 1
        dest = emit(h)
        assert dest not in {26, 30, 13, 51} and int(bank.stock[h]) == 1

    for _ in range(3 * N):
        near = emit(CALLER)
        if near not in FAR:
            continue
        far = emit(near)
        if far != FAR[near]:
            continue
        if early:
            pilot(near)
        back = emit(far)
        if back == near:
            stop = emit(near)
            assert stop not in {26, 30, 13, 51}
        if not early:
            pilot(near)
    assert int(bank.stock.sum() - source.stock.sum()) == 3 * N + pilots.total()
    return dict(words=since(bank, initial), marks=marks)


def acquire():
    records = {}
    pairs = [(0, 3), (2, 9), (4, 13), (6, 1)]
    for seed in (1501, 1502):
        cold = Settlement(
            prepare(202, seed=seed, stock=4, reverse_priority=True)
        ).advance()
        prior = archive(seed)
        for mask in range(16):
            source = settle(cold, grants(mask, pairs, "location"))
            assert (
                since(source, checkpoint(cold))
                == prior["modes"]["location"]["runs"][str(mask)]["words"]
            )
            records[f"{seed}/{mask}"] = {
                name: collect(source, early)
                for name, early in (("early", True), ("late", False))
            }
    return records


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("--record", action="store_true")
    opts = p.parse_args()
    if not __debug__:
        p.error("Enable assertions")
    raw = json.dumps(acquire(), sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "pilot-books.json.gz"
    if opts.record:
        path.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("64 equal-dose near-pilot orders reproduced.")
