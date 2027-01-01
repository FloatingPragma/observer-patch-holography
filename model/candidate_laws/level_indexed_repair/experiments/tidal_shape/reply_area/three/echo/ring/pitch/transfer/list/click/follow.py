"""New lists for the forecast of the replies at 8."""

from gzip import compress, decompress
from hashlib import sha256, shake_256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
BOOK = HERE / "follow.json.gz"
LENGTH = 4400
COUNT = 128


def tickets(q, i):
    key = f"8/first/20270102/1486/{q}/{i}".encode()
    return bytes(v < 256 // q for v in shake_256(key).digest(LENGTH))


def freeze():
    seqs = [tickets(q, i) for q in (2, 4) for i in range(COUNT)]
    forecast = run_path(str(HERE / "check.py"))["forecast"]
    return sha256(b"".join(seqs)).hexdigest(), sha256(
        b"".join(map(forecast, seqs))
    ).hexdigest()


def collect(write):
    run = run_path(str(HERE.parent / "run.py"))
    row, a = run["reps"](False)
    books = {}
    for q in (2, 4):
        lines = []
        for i in range(COUNT):
            b = run["run"](a, row["sites"], row["first"], 12000, tickets(q, i), False)
            lines.append(b[1].hex())
        books[str(q)] = lines
        print("completed", q, flush=True)
    raw = json.dumps(books, sort_keys=True, separators=(",", ":")).encode()
    if write:
        with BOOK.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert raw == decompress(BOOK.read_bytes())
    print(sha256(raw).hexdigest(), flush=True)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"], ["--freeze"]):
        raise SystemExit(
            "Enable assertions. --freeze prints forecasts, --record creates once."
        )
    print(*freeze(), flush=True)
    if "--freeze" not in sys.argv:
        collect("--record" in sys.argv)
