"""Record native early payments for three source stocks and a mark-erased control."""
from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
original = run_path(str(HERE.parent / "acquire.py"))
prepare, Settlement = original["prepare"], original["Settlement"]
DEPTH = 12
VISITS = DEPTH + 1


def capture(turned):
    mesh = prepare(202, placement=1, seed=1477, stock=4)
    origin = mesh.sources[0]
    indices = {2 * h + b: 2 * i + b for i, h in enumerate(mesh.names) for b in (0, 1)}
    baseline = json.loads(gzip.decompress((HERE.parent / "books.json.gz").read_bytes()))
    chart = {int(u): row for u, row in baseline["charts"].items()}
    depth, _ = run_path(str(HERE.parent / "read.py"))["chart_distances"](
        chart, 158, baseline["radius"]
    )
    assert indices[158] == origin
    sites = sorted(u for u, distance in depth.items() if distance <= DEPTH + 2)
    ids = [indices[u] for u in sites]
    arms = {}
    if turned:
        settings = [("side1", 2, 1, 1), ("side2", 2, 1, 2)]
    else:
        settings = [("one", 2, 1, 0), ("erased", 2, 0, 0), ("held", 1, 1, 0), ("three", 4, 1, 0)]
    assert mesh.hand[origin] == 0
    for label, stock, mark, side in settings:
        funds, masks = mesh.stock.copy(), mesh.mask.copy()
        funds[origin], masks[origin] = stock, mark
        hands = mesh.hand.copy()
        hands[origin] = side
        bank = Settlement(replace(mesh, stock=funds, mask=masks, hand=hands))
        cuts = {u: bytearray() for u in sites}
        previous = [0] * len(sites)
        for _ in range(VISITS):
            bank.advance(limit=1)
            counts = (bank.credit[ids] + bank.debit[ids]).tolist()
            for u, a, b in zip(sites, previous, counts, strict=True):
                cuts[u].append(b - a)
            previous = counts
        arms[label] = {
            u: [bank.words(i).tobytes().hex(), cuts[u].hex()]
            for u, i in zip(sites, ids, strict=True)
        }
    return arms


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    for turned, filename in [(False, "books.json.gz"), (True, "turns.json.gz")]:
        path = HERE / filename
        data = json.dumps(capture(turned), sort_keys=True, separators=(",", ":")).encode()
        if sys.argv[1:] and not path.exists():
            with path.open("xb") as stream:
                stream.write(gzip.compress(data, mtime=0))
        assert gzip.decompress(path.read_bytes()) == data
    print("All six native arms match the recorded notebooks and service cuts.")
