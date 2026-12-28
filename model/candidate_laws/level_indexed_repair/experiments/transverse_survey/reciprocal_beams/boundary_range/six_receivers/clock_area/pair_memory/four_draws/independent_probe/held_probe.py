"""Test the same independently funded flux and return-count instruments on opening 1503."""

from argparse import ArgumentParser
from itertools import product
import gzip
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from acquire_probe import four, prepare_history, final, measure  # noqa: E402
from storage import pack  # noqa: E402


def run():
    historic = four.source_archive(1503)
    cold = four.Settlement(
        four.prepare(202, seed=1503, stock=4, reverse_priority=True)
    ).advance()
    out = {}
    for masks in product(range(2), repeat=4):
        source, stages = prepare_history(cold, historic, masks, {}, True)
        bank, window, clear = final(source, False)
        out["".join(map(str, masks))] = dict(
            stages=stages, final=window, clear=clear, flights=measure(bank)
        )
    return out


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    opts = parser.parse_args()
    if not __debug__:
        parser.error("Assertions required")
    raw = pack(run())
    target = HERE / "held-books.json.gz"
    if opts.record:
        target.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(target.read_bytes()) == raw
    print("All sixteen held source words on 1503, with no comparison answering.")
