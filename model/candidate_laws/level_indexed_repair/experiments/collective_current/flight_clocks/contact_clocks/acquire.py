"""Capture the ordinary opening, then check every paid word by two other traversals."""

import argparse
import gzip
from hashlib import sha256
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from panels import encode, panels, settings, transfer

sys.path.insert(0, str(HERE.parents[3]))
from engine import VERSION, Settlement, prepare
from reference import run


def capture(options, scalar):
    a = prepare(**options)
    bank = Settlement(a).advance()
    assert bank.settled and VERSION == "level_indexed_repair/0.1"
    cross = Settlement(a).advance(reverse=True)
    assert cross.settled and cross.fingerprint() == bank.fingerprint()
    del cross
    if scalar:
        for name, value in run(a).items():
            assert np.array_equal(value, getattr(bank, name)), name

    near = {h: a.near[h].tolist() for h in range(a.sink) if a.active[h]}
    keep = {h for p in panels(near) for h in p}
    for _ in range(3):
        keep |= {j for h in keep for j in near[h] if j in near}
    sites = {
        str(h): dict(near=near[h], priority=a.priority[h].tolist(),
                     words=bank.words(h).tobytes().hex())
        for h in keep
    }
    print(options, len(bank.tape), bank.fingerprint(), flush=True)
    return dict(law=VERSION, settings=options, fingerprint=bank.fingerprint(),
                entries=len(bank.tape), sites=sites)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--scalar", action="store_true", help="Also replay the scalar executor")
    parser.add_argument("--capture", action="store_true", help="Write a new file once")
    parser.add_argument("--pointer", action="store_true", help="Use the new pointer exposures")
    args = parser.parse_args()
    openings = transfer() if args.pointer else settings()
    data = encode([capture(options, args.scalar) for options in openings])
    path = HERE / ("pointer-books.json.gz" if args.pointer else "books.json.gz")
    if args.capture:
        with path.open("xb") as f:
            f.write(gzip.compress(data, mtime=0))
    assert gzip.decompress(path.read_bytes()) == data
    print("Uncompressed SHA256", sha256(data).hexdigest())


if __name__ == "__main__":
    main()
