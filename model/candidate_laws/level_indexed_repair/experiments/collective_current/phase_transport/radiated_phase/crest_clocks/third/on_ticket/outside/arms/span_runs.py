"""Acquire first exchanges with two orders and all four independent label controls."""

from hashlib import sha256
import json
import lzma
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
TEST = run_path(str(HERE / "span.py"))
LAB = run_path(str(HERE / "order_runs.py"))


def capture():
    assert LAB["NATIVE"]["VERSION"] == "level_indexed_repair/0.1"
    _, sites = next(TEST["LAB"]["openings"]())
    archive = []
    for ring in TEST["rings"](sites):
        for order in ("opposed", "reversed"):
            trials = []
            for bits in range(16):
                bank, rows = LAB["settle"](LAB["prepare"](order, bits, ring=ring))
                # Keep the first exchange and commit to the rest of every book.
                prefix = [[rows[h][1], rows[h][2][:12]] for h in ring]
                digest = sha256(json.dumps(rows, separators=(",", ":")).encode()).hexdigest()
                trials.append([prefix, digest])
            archive.append([ring, order, trials])
        if len(archive) % 12 == 0:
            print(len(archive) * 16, "openings", flush=True)
    return json.dumps(archive, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record only for a missing archive.")
    raw = capture()
    file = TEST["FILE"]
    if sys.argv[1:]:
        with file.open("xb") as dst:
            dst.write(lzma.compress(raw))
    assert lzma.decompress(file.read_bytes()) == raw
    print(file.stat().st_size, sha256(file.read_bytes()).hexdigest(), sha256(raw).hexdigest())
