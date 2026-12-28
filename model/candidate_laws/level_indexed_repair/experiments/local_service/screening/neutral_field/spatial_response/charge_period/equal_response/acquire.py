"""Acquire the hidden single-donor comparison on one settled native bank."""
import argparse
import gzip
import json
from pathlib import Path
from random import Random
import runpy

HERE = Path(__file__).resolve().parent
source = runpy.run_path(str(HERE.parent / "acquire.py"))
native, spatial, seed = source["native"], source["spatial"], source["SEED"]


def acquire():
    mesh = native["prepare"](0, seed=seed, stock=4, placement=1, reverse_priority=False)
    cold = native["Settlement"](mesh).advance()
    assert cold.settled and (cold.stock[:38] == 1).all()
    doors = [[38 if v == mesh.sink else int(v) for v in row] for row in cold.near[:38]]
    intake = cold.priority[:38].tolist()
    book = dict(doors=doors, intake=intake, trials={})
    key = dict(startingHands=mesh.hand[:38].tolist(), cold=native["books"](cold, [0] * 38), trials={})
    witness = {}
    origins = [None, 22, 24, 28]
    Random(seed).shuffle(origins)
    for label, site in zip("ABCD", origins, strict=True):
        bank, source_window = native["funded"](cold, {} if site is None else {site: 1})
        book["trials"][label] = spatial["train"](bank)
        receipt = 3 + intake[7].index(2)
        witness[label] = sum(w % 8 == receipt for w in bytes.fromhex(source_window[7]))
        key["trials"][label] = dict(site=site, source=source_window)
    book["receiptsAt7From2"] = witness
    return {"windows.json.gz": book, "key.json.gz": key}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    for name, payload in acquire().items():
        raw = json.dumps(payload, separators=(",", ":"), sort_keys=True).encode()
        path = HERE / name
        if args.record:
            with path.open("xb") as out:
                out.write(gzip.compress(raw, mtime=0))
        assert gzip.decompress(path.read_bytes()) == raw
        print(f"{name}: {path.stat().st_size} compressed bytes")
