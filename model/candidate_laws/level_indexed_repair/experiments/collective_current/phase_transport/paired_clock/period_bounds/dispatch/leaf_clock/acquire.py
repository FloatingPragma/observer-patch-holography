"""Run both five-command loops in opposite sandwiches on the two native mounts."""
import gzip
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
NBOOK = run_path(str(HERE.parent / "memory.py"))["NBOOK"]
LAB = run_path(str(NBOOK / "acquire.py"))
LOOPS = {"A": "PZ WZ PN NP NN".split(), "B": "PN WN ZN PZ ZP".split()}


def acquire():
    _, code, _ = LAB["TEST"]["local_reader"]()
    priors = LAB["TEST"]["LAB"]["read"]("books.json.gz")
    data = {}
    for design in ("ABA", "BAB"):
        pairs = [pair for label in design for pair in LOOPS[label]]
        data[design] = {
            mount: LAB["drive"](*map(int, mount.split("/")), priors[mount], pairs, code)
            for mount in ("5/1", "6/-1")
        }
    raw = json.dumps(data, separators=(",", ":"), sort_keys=True).encode()
    path = HERE / "aliases.json.gz"
    if sys.argv[1:] == ["--record"]:
        with path.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("Native W aliases verified", sha256(raw).hexdigest())


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for replay")
    acquire()
