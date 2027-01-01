"""Forecast the adaptive positive-L Z sequence from observer 0's own book.

No detector is connected to this source. The laboratory supplies the word
conversion and the first-U responses on fresh copies. Only the selected Z
signs control the original waits. Retaining the parity of the starting
receipt changes the conditional law without changing any wait.
"""

from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

import numpy as np


HERE = Path(__file__).resolve().parent
LAW = next(p for p in HERE.parents if (p / "service.c").is_file())
ADAPT = LAW / "openRSI/community/spacing/adaptive"
TEST = run_path(str(ADAPT / "check.py"))
IDENTIFY = run_path(str(HERE / "identify.py"))["identify"]
FIRST, STEP = TEST["READER"]["FIRST"], TEST["READER"]["H"][0]
N = TEST["N"]
MAX = TEST["MAXIMUM"][-1]
GAPS_SHA = "174be8049982e37c2be86c0b1ef132808c0beda2ae550c9b609976b893cd1cdd"


def detector():
    """Replay the 192 native releases and compose the four first U answers."""
    native, _ = run_path(str(TEST["STREAM"].parent / "read.py"))["archive"]()
    fixed = TEST["FIX"]["SOURCE"]["table"](native, 1, 0)
    return bytes(int(u.bit_count() % 2 == 0) for u, _, _ in fixed)


def four(signs, starts, parity):
    """Independent control with one calibrated bit, no feedback from Z.

    Each half uses two short intervals displaced by -48 mod 256 and two
    long ones displaced by -24576 mod 131072. Each joint overlap is 1/16.
    The long arcs and their overlap contain equal counts of each short
    residue, so the two pairs factor. The bit chooses which pair comes first.

    With unbounded waits, signs plus this bit can even split eight times.
    Within a parity class the effective 17-bit counter has 65,536 positions.
    Future high questions range over every translate of a 16,384-position
    arc, since moving a wait by two steps moves that arc by an odd shift.
    Sliding by one position changes the overlap with a retained subset by
    at most one. Its mean is one quarter of that subset, so it attains that
    value whenever integral. Each split leaves sizes in ratio 1:3, hence
    eight splits leave odd sizes. This argument gives no short wait bound.
    Only the four fixed offsets per class below are tested on these books.
    """
    assert 112 * STEP % 256 == 256 - 48
    assert 57344 * STEP % (1 << 17) == (1 << 17) - 24576
    for bit, offsets in enumerate(((0, 1, 112, 57345), (0, 1, 113, 57344))):
        trials = starts[parity == bit]
        code = np.zeros_like(trials)
        for displacement in offsets:
            code = 2 * code + signs[trials + displacement]
        assert np.bincount(code).tolist() == [
            N // 2 // 256 * 3 ** (4 - i.bit_count()) for i in range(16)
        ]


def local(row, table):
    """Use only the public chart, 0's priority and 0's book, in receipt order."""
    inferred = IDENTIFY(row, through=None)
    offset = inferred["offset"]
    # At the decisive entry 0 can forecast all signs as functions of future
    # feeder ordinals. Check afterwards that the full tail really arrives.
    starts = np.arange(N, dtype=np.int64)
    marks = np.arange(FIRST, FIRST + N + MAX, dtype=np.int64)
    phases = (offset + STEP * marks) % N
    words = (phases >> np.where(phases & 1, 10, 1)) & 511
    signs = np.frombuffer(table, dtype=np.uint8)[words]
    assert np.array_equal(signs, (32 <= words % 128) & (words % 128 < 64))
    code = 3 + row["order"][0].index(7)
    receipts = (
        np.flatnonzero(
            np.frombuffer(bytes.fromhex(row["words"][0]), dtype=np.uint8) == code
        )
        + 1
    )
    assert len(receipts) >= marks[-1] and inferred["entry"] < receipts[FIRST - 1]

    # Existing independent reader checks all 255 exact splits through eight
    # and all 512 deviations of two starts each at nine.
    cells = TEST["walk"](signs.tobytes(), 9)
    waits = np.array([0] + [TEST["GAPS"][bin(i)[3:]] for i in range(1, 512)])
    node = np.ones_like(starts)
    at = starts.copy()
    # Only one extra bit of 0's local starting ordinal is retained. Relabel
    # its two values with the previously inferred offset for comparison.
    parity = ((starts + FIRST) & 1) ^ (offset & 1)
    assert np.array_equal(parity, phases[:N] & 1)
    for depth in range(1, 10):
        at += waits[node]
        node = 2 * node + signs[at]
        assert (at - starts).max() == TEST["MAXIMUM"][depth - 1]
        base = 1 << depth
        split = np.bincount(2 * (node - base) + parity, minlength=2 * base).reshape(
            base, 2
        )
        assert split.sum(axis=1).tolist() == cells[base : 2 * base]
        if depth <= 2:
            assert (split[:, 0] == split[:, 1]).all()
        if depth == 3:
            # Rows 10 and 11 mean first positive then negative or positive.
            # Columns are starting counter even and odd, respectively.
            thirds = split.reshape(4, 2, 2)
            assert thirds[2].tolist() == [[24576, 49152], [24576, 0]]
            assert thirds[3].tolist() == [[16384, 8192], [0, 8192]]
            assert (thirds[:, 1, 0] != thirds[:, 1, 1]).all()

    # Seven negatives and one positive. Both ninth answers occur even with
    # matching feedback inputs, waits and starting parity.
    examples = []
    for answer in (0, 1):
        i = int(np.flatnonzero(node == 512 + 2 + answer)[0])
        examples.append((FIRST + i, FIRST + int(at[i]), answer))
    assert examples[0][1] - examples[0][0] == examples[1][1] - examples[1][0]
    assert examples[0][0] % 2 == examples[1][0] % 2
    assert cells[511] == 8 and cells[1023] == 0
    four(signs, starts, parity)
    return dict(
        offset=offset,
        group=inferred["group"],
        entry=inferred["entry"],
        arrivals=len(receipts),
        thirds=thirds.tolist(),
        ninth=examples,
    )


def check(pooled=True):
    if not __debug__:
        raise ValueError("Enable assertions.")
    assert sha256((ADAPT / "gaps.json").read_bytes()).hexdigest() == GAPS_SHA
    TEST["table"]()
    table = detector()
    raw = decompress((ADAPT / "long.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == TEST["LONG"]
    results = {}
    for row in json.loads(raw):
        key = (row["level"], row["reverse_priority"])
        assert key not in results
        # Neither the hidden hands nor the other workers' books reach local().
        chart = {k: row[k] for k in ("ids", "near", "sink")}
        chart.update(words=[row["words"][0]], order=[row["order"][0]])
        results[key] = local(chart, table)
        if pooled:
            # Only after the local inference, compare every predicted residue
            # with the independent matched-payment reconstruction.
            actual = TEST["READER"]["marks"](row, extra=MAX, deposit=1_760_000)
            indices = np.arange(FIRST, FIRST + N + MAX, dtype=np.int64)
            assert np.array_equal(actual, (results[key]["offset"] + STEP * indices) % N)
        print(key, results[key])
    assert set(results) == {(level, p) for level in (2, 202) for p in (False, True)}
    assert all(r["thirds"] == results[2, False]["thirds"] for r in results.values())
    return results


def main():
    check()
    print("Eight Z trials pass on signs alone. Starting parity separates the third.")


if __name__ == "__main__":
    main()
