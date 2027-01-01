"""Read the four signed tapes at fixed spacings. Count all original starts."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
STREAM = (
    HERE.parents[2]
    / "experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/choice/trine/quarter/four/stream"
)
SOURCE = run_path(str(STREAM / "forecast/check.py"))
READER = SOURCE["READER"]
N = READER["N"]
JUMP = READER["H"][0] % N
assert (N, JUMP) == (524288, 487483)


def both(shift):
    if shift % 2:
        return N // 16

    def overlap(length):
        b = shift % (4 * length)
        return max(0, length - min(b, 4 * length - b))

    return N // 8 * (512 * overlap(64) + overlap(32768)) // 32768


def theory():
    # Even shifts repeat every 2^17. The pair is balanced only if
    # the low intervals overlap on half and the high intervals miss.
    for d in range(0, 1 << 17, 2):
        assert (both(d) == N // 16) == (d % 256 in (32, 224) and 32768 <= d <= 98304)
    assert next(i for i in range(2, N, 2) if both(i * JUMP) == N // 16) == 608
    assert (608 * JUMP % 256, 608 * JUMP % (1 << 17)) == (32, 35872)
    assert both(304 * JUMP) != N // 16
    # Independent increments for the comparison with a supplied random draw.
    offers = [(i * 64 + j * 32768) % N for i in range(4) for j in range(4)]
    for dim in (256, 131072):
        hist = Counter(p % dim for p in offers)
        assert hist == Counter((p + dim // 4) % dim for p in offers)
    assert len(set(offers)) == 16


def replay(row, positive):
    marks = READER["marks"](row, extra=913)
    assert len(marks) == N + 913 and len(set(marks[:N])) == N
    signs = bytes(positive[(p >> (10 if p & 1 else 1)) & 511] for p in marks)

    def count(i):
        return sum(a & b for a, b in zip(signs[:N], signs[i : i + N], strict=True))

    assert count(2) == 0
    for i in (1, 303, 304, 305, 608):
        assert count(i) == both(i * JUMP)
    ideal = {
        bits: (N // 64) * 3 ** (3 - sum(bits)) for bits in product((0, 1), repeat=3)
    }
    for step in (303, 305):
        samples = Counter(
            zip(*(signs[i : i + N] for i in (0, step, 608, 608 + step)), strict=True)
        )
        prefix = Counter()
        suffix = Counter()
        for r, n in samples.items():
            prefix[r[:3]] += n
            suffix[r[1:]] += n
        assert prefix == suffix == ideal
        assert samples[1, 1, 1, 1] == 0
    print(
        row["level"],
        row["reverse_priority"],
        "pairs at 304 and 608",
        count(304),
        count(608),
        "three positives",
        ideal[1, 1, 1],
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    theory()
    native, _ = run_path(str(STREAM.parent / "read.py"))["archive"]()
    fixed = SOURCE["table"](native, 1, 0)
    positive = bytes(int(u.bit_count() % 2 == 0) for u, _, _ in fixed)
    assert [w for w in range(512) if positive[w]] == [
        w for w in range(512) if 32 <= w % 128 < 64
    ]
    raw = decompress((STREAM / "books.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == READER["DIGEST"]
    rows = json.loads(raw)
    assert [(r["level"], r["reverse_priority"]) for r in rows] == [
        (i, k) for i in (2, 202) for k in (False, True)
    ]
    for row in rows:
        replay(row, positive)
