"""Run the reference payments. No grant depends on the readings."""

from gzip import compress, decompress
from hashlib import sha256, shake_256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
OUT = HERE / "books.json.gz"
PROBE = bytes([1, 0]) * 40
EARLY = bytes([1]) + bytes(79)
LATE = bytes(79) + bytes([1])
MOTION = (bytes(29), bytes(), bytes(11), bytes(80), EARLY, bytes(11), LATE)
NAMES = ("advance", "repeat", "reverse", "wait", "early", "reverse", "late")


def programs():
    # Two uninterrupted releases, each with 40 passes through the table.
    for priority in (False, True):
        yield "motion", priority, 64, MOTION * 40
    for number in range(40):
        raw = shake_256(f"8/40/phase-scan-20270102/{number}".encode()).digest(80 * 32)
        toss = bytes(v < 128 for v in raw)
        yield (
            "fair",
            False,
            64 + number,
            tuple(toss[i : i + 80] for i in range(0, len(toss), 80)),
        )
    for number in range(40):
        for name, gap in (("blank", bytes(80)), ("early", EARLY), ("late", LATE)):
            yield name, False, 64 + number, (gap,)


def grants(warm, gaps):
    return bytes(warm) + PROBE + b"".join(g + PROBE for g in gaps)


def main(write):
    engine = run_path(str(HERE.parents[1] / "run.py"))
    labs = {prior: engine["reps"](prior) for prior in (False, True)}
    rows = []
    for name, priority, warm, gaps in programs():
        row, a = labs[priority]
        seq = grants(warm, gaps)
        args = (a, row["sites"], row["first"], 3 * len(seq) + 3, seq)
        books = engine["run"](*args, False)
        if name == "motion":
            assert books == engine["run"](*args, True)
        rows.append([name, priority, warm, [b.hex() for b in books]])
        if name == "motion" or len(rows) % 40 == 0:
            print(len(rows), name, len(seq), flush=True)
    body = json.dumps(rows, separators=(",", ":")).encode()
    if write:
        with OUT.open("xb") as f:
            f.write(compress(body, mtime=0))
    assert body == decompress(OUT.read_bytes())
    print(sha256(body).hexdigest())


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use assertions. --record creates once.")
    main("--record" in sys.argv)
