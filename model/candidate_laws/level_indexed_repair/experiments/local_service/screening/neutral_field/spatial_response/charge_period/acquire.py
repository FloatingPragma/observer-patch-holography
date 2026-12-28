"""Run one held native opening. Store probe windows separately from the source key."""
import argparse
import gzip
import json
from pathlib import Path
from random import Random
import runpy

HERE = Path(__file__).resolve().parent
SEED = 6266
spatial = runpy.run_path(str(HERE.parent / "acquire.py"))
native = spatial["native"]


def acquire():
    mesh = native["prepare"](0, seed=SEED, stock=4, placement=1, reverse_priority=False)
    cold = native["Settlement"](mesh).advance()
    assert cold.settled and (cold.stock[:38] == 1).all() and sum(mesh.active) == 38
    doors = [[38 if v == mesh.sink else int(v) for v in row] for row in cold.near[:38]]
    probe = dict(doors=doors, intake=cold.priority[:38].tolist(), trials={})
    key = dict(startingHands=mesh.hand[:38].tolist(), cold=native["books"](cold,[0]*38), trials={})
    doses = [0, 1, 2159, 2160, 2161]
    Random(SEED).shuffle(doses)
    for name, dose in zip("ABCDE", doses, strict=True):
        bank, source = native["funded"](cold, {28: dose} if dose else {})
        probe["trials"][name] = spatial["train"](bank)
        key["trials"][name] = dict(dose=dose, source=source)
    return {"probes.json.gz": probe, "source-key.json.gz": key}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    for name, data in acquire().items():
        raw = json.dumps(data, separators=(",",":"), sort_keys=True).encode()
        path = HERE / name
        if args.record:
            with path.open("xb") as out:
                out.write(gzip.compress(raw, mtime=0))
        assert gzip.decompress(path.read_bytes()) == raw
        print(f"{name}: {path.stat().st_size} compressed bytes")
