"""Open the existing optical shutter on three new marks of O's clock."""

from pathlib import Path
from runpy import run_path
import gzip
import json
import sys

HERE = Path(__file__).resolve().parent
APPARATUS = run_path(str(HERE.parent / "acquire.py"))


def run(gate, mode, width, record):
    labelled = APPARATUS["expose"](width, mode, gate)

    # The acquisition checks all ordinary bytes before this compression.
    # Store just the extra optical bit, packed in the local journal order.
    def pack(hex_words):
        words = bytes.fromhex(hex_words)
        bits = sum((word >> 7) << j for j, word in enumerate(words))
        return bits.to_bytes((len(words) + 7) // 8, "little").hex()

    tags = {
        key: {h: pack(v) for h, v in book.items()} for key, book in labelled.items()
    }
    data = json.dumps(tags, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / f"{width}-{mode}-{gate}.json.gz"
    if record:
        with path.open("xb") as f:
            f.write(gzip.compress(data, mtime=0))
    assert gzip.decompress(path.read_bytes()) == data
    print(width, mode, gate, len(tags), "native preparations", flush=True)


if __name__ == "__main__":
    import argparse

    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("gate", type=int, choices=[10, 16, 21])
    cli.add_argument("--mute", action="store_true")
    cli.add_argument("--held", action="store_true")
    cli.add_argument("--record", action="store_true")
    opts = cli.parse_args()
    if not __debug__:
        sys.exit("Enable assertions.")
    run(
        opts.gate,
        "no-reflection" if opts.mute else "both",
        18 if opts.held else 14,
        opts.record,
    )
