"""Read the original two stations on the unmodified stock-four opening."""

import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "acquire.py"))
P = LAB["P"]


def pair(level, seed, reverse_priority):
    opening = LAB["prepare"](level, seed=seed, reverse_priority=reverse_priority)
    left = P.Settlement(opening).advance()
    right = P.Settlement(opening).advance(reverse=True)
    assert left.settled and right.settled
    assert (left.tape == right.tape).all() and (left.credit == right.credit).all()
    assert (left.debit == right.debit).all()

    def book(u, v):
        return dict(address=opening.address(u), slot=int(u),
                    outgoing=list(opening.near[u]).index(v),
                    incoming=3+list(opening.priority[u]).index(v),
                    words=left.words(u).tobytes().hex())

    return dict(ada=book(0, opening.bea), bea=book(opening.bea, 0),
                tape_hash=sha256(left.tape.tobytes()).hexdigest())


def main(record):
    rows = {f"{level}/{arm}": pair(level, seed, priority)
            for level in (0, 1, 2, 3, 202)
            for arm, seed, priority in (("default", 1477, False), ("doors", 2026, False),
                                        ("priority", 1477, True))}
    path = HERE / "traffic.json.gz"
    if record:
        with path.open("xb") as writer:
            text = json.dumps(rows, sort_keys=True, separators=(",", ":"))
            writer.write(gzip.compress(text.encode(), mtime=0))
    assert json.loads(gzip.decompress(path.read_bytes())) == rows
    print(sha256(path.read_bytes()).hexdigest())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main(parser.parse_args().record)
