"""Fresh list prediction at observer 3 and native acquisition at 8 and 3."""

from gzip import compress, decompress
from hashlib import sha256, shake_256
from pathlib import Path
from runpy import run_path
import json
import sys

HERE = Path(__file__).resolve().parent
BOOK = HERE / "joint.json.gz"
LENGTH = 4400
COUNT = 64


def tickets(q, i):
    key = f"8/3/joint/20270102/1486/{q}/{i}".encode()
    return bytes(v < 256 // q for v in shake_256(key).digest(LENGTH))


def prediction(grants, d=37):
    flags = bytearray()
    for g in grants[:-1]:
        flags.append(d == 29 and g == 1)
        d = (d + 29 + g) % 40
    return bytes(flags[2:])


def freeze():
    seqs = [tickets(q, i) for q in (2, 4) for i in range(COUNT)]
    return sha256(b"".join(seqs)).hexdigest(), sha256(
        b"".join(map(prediction, seqs))
    ).hexdigest()


def collect(folder, write):
    run = run_path(str(folder / "run.py"))
    row, a = run["reps"](False)
    books = {}
    for q in (2, 4):
        lines = []
        for i in range(COUNT):
            b = run["run"](a, row["sites"], row["first"], 12000, tickets(q, i), False)
            lines.append([b[1].hex(), b[6].hex()])
        books[str(q)] = lines
        print("completed", q, flush=True)
    raw = json.dumps(books, sort_keys=True, separators=(",", ":")).encode()
    if write:
        with BOOK.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert raw == decompress(BOOK.read_bytes())
    print(sha256(raw).hexdigest(), flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(*freeze(), flush=True)
    if "--freeze" not in sys.argv:
        folder = (
            HERE.parents[1]
            if len(sys.argv) == 1 or sys.argv[1].startswith("--")
            else Path(sys.argv[1]).resolve()
        )
        collect(folder, "--record" in sys.argv)
