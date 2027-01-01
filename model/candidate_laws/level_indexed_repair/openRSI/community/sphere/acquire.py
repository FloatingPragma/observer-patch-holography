"""Measure six issue responses and each observer's last issued door."""

from dataclasses import replace
from gzip import compress, decompress
from hashlib import sha256
from pathlib import Path
from random import Random
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2]))
from engine import Settlement, totals  # noqa: E402
from opening import prepare  # noqa: E402

FIRST = 2027010100
COUNT = 32768
RIM = range(32, 38)


def tree(rng, near):
    """Loop-erased walks to the collector. Store last doors."""
    inside = {40}
    doors = [-1] * 38
    for start in range(38):
        here = start
        while here not in inside:
            j = rng.randrange(3)
            doors[here] = j
            here = near[here][j]
        here = start
        while here not in inside:
            inside.add(here)
            here = near[here][doors[here]]
    return doors


def pack(row):
    code = 0
    for x in reversed(row):
        code = code * 3 + int(x)
    return code.to_bytes(8, "little")


def panel(resident, hand, original):
    out = bytearray()
    for u in RIM:
        stock = resident.stock.copy()
        stock[u] += 1
        a = replace(resident, stock=stock, hand=hand)
        _, _, sent = totals(a)
        reads = sent[32:38].sum(axis=1)
        if original is not None:
            base, parent = original
            funded = base.stock.copy()
            funded[u] += 1
            other = Settlement(replace(base, stock=funded)).advance(reverse=True)
            assert np.array_equal(other.sent - parent.sent, sent)
            assert np.array_equal(other.debit[32:38] - parent.debit[32:38], reads)
        out.extend(reads.tolist())
    return out


def main():
    base = prepare(0)
    assert base.sink == 40 and np.flatnonzero(base.active).tolist() == list(range(38))
    near = base.near[:38].tolist()
    resident = replace(base, stock=base.active.astype(np.int32))
    rng = Random(2027010101)
    data = bytearray(v for line in near for v in line)
    for k in range(COUNT):
        seed = FIRST + k
        hand = np.random.default_rng(seed).integers(3, size=41, dtype=np.int32)
        original = replace(base, seed=seed, hand=hand)
        direct = k % 256 == 0
        if direct:
            assert np.array_equal(prepare(0, seed=seed).hand, hand)
        bank = Settlement(original).advance()
        assert bank.settled and bank.stock[40] == 114
        last = (bank.hand[:38] - 1) % 3
        if direct:
            for i in range(38):
                assert [x & 7 for x in bank.words(i).tolist() if (x & 7) < 3][
                    -1
                ] == last[i]
        data.extend(pack(hand[:38]))
        data.extend(pack(last))
        data.extend(panel(resident, bank.hand, (original, bank) if direct else None))
        control = tree(rng, near)
        chosen = hand.copy()
        chosen[:38] = [(z + 1) % 3 for z in control]
        data.extend(pack(control))
        data.extend(panel(resident, chosen, None))
    dest = HERE / "books.gz"
    if sys.argv[1:]:
        with dest.open("xb") as f:
            f.write(compress(bytes(data), mtime=0))
    assert decompress(dest.read_bytes()) == data
    print(COUNT, "openings and control trees", sha256(data).hexdigest())


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Run python3 -IB acquire.py [--record]")
    main()
