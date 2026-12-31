"""Open all other books for the repeated local turns selected after the forecast."""

import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

import numpy as np

HERE = Path(__file__).resolve().parent
P = run_path(str(HERE / "acquire.py"))["P"]
from opening import prepare  # noqa: E402

CASES = ((0, 1477, 17), (1, 1477, 112), (2, 1477, 337), (2, 2026, 521), (2, 4129, 163))


def replay(level, seed, u, original, reverse):
    mesh = prepare(level, seed=seed, stock=4)
    bank = P.Settlement(mesh).advance(reverse=reverse)
    assert bank.settled and sha256(bank.tape.tobytes()).hexdigest() == original["tape"]
    grant = {u: original["dose"]}
    cuts = bank.credit + bank.debit
    fork = P.advance_reserved(P.reserve(bank, grant), grant, reverse=reverse)
    assert fork.settled and not fork.remaining
    words = {str(v): fork.words(v)[cuts[v]:].tobytes().hex()
             for v in np.flatnonzero(fork.credit + fork.debit != cuts)}
    assert words[str(u)] == original["books"][str(u)]["release"]
    return words


def main(record):
    data = {}
    original = json.loads(gzip.decompress((HERE / "opening.json.gz").read_bytes()))
    for level, seed, u in CASES:
        case = f"{level}/{seed}"
        books = replay(level, seed, u, original[case], False)
        assert books == replay(level, seed, u, original[case], True)
        data[case] = dict(u=u, books=books)
    path = HERE / "witness.json.gz"
    if record:
        with path.open("xb") as writer:
            text = json.dumps(data, sort_keys=True, separators=(",", ":"))
            writer.write(gzip.compress(text.encode(), mtime=0))
    assert json.loads(gzip.decompress(path.read_bytes())) == data
    print(sha256(path.read_bytes()).hexdigest())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main(parser.parse_args().record)
