"""Record the forecast before acquiring any new joint or serial flight."""

import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "four_body_field")]
from books import settle, working_books
from engine import Settlement, prepare
from predict import closing_counts, forecast

BASE = [0, 1, 8]
SEED = 2713


def packed(books):
    return {name: book["words"] for name, book in books.items() if book["words"]}


def acquire(part):
    mesh = prepare(level=0, seed=SEED, stock=4, placement=1, reverse_priority=True)
    opening = Settlement(mesh).advance()
    reference = settle(opening, BASE)
    prefix = working_books(opening, opening)
    for book in prefix.values():
        del book["words"]
    background = packed(working_books(opening, reference))
    closed = closing_counts(prefix, background)
    assert set(closed) == set(range(38))
    paths = {str(u): forecast(closed, int(mesh.sink), u) for u in sorted(closed)}
    forecast_record = dict(
        seed=SEED,
        base=BASE,
        sink=int(mesh.sink),
        opening=prefix,
        reference=background,
        paths=paths,
    )
    if part == "forecast":
        return forecast_record
    frozen = gzip.decompress((HERE / "held-forecast.json.gz").read_bytes())
    assert forecast_record == json.loads(frozen)
    scans = []
    for u in sorted(closed):
        joint = settle(opening, BASE + [u])
        serial = settle(reference, [u])
        scans.append(
            dict(
                source=u,
                joint=packed(working_books(opening, joint)),
                serial=packed(working_books(reference, serial)),
            )
        )
    return dict(forecastSHA256=sha256(frozen).hexdigest(), scans=scans)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("part", choices=("forecast", "flights"))
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        cli.error("Run with assertions enabled")
    value = acquire(args.part)
    raw = json.dumps(value, separators=(",", ":"), sort_keys=True).encode()
    path = HERE / f"held-{args.part}.json.gz"
    if args.record:
        path.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(args.part, sha256(raw).hexdigest(), "38 donors")
