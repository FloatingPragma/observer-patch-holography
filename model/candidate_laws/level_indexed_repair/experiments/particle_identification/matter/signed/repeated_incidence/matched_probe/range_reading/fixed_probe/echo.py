"""Pulse the actual two-unit preparations and read the response from the caller's book."""

import argparse
from collections import Counter
from dataclasses import replace
import gzip
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
a = runpy.run_path(str(HERE / "acquire.py"))
lab, sphere = a["lab"], a["sphere"]
P, S = a["probe"], a["source"]


def record(width):
    prior = json.loads(gzip.decompress((a["BASE"] / "books.json.gz").read_bytes()))
    samples = []
    for ref in prior["panels"]:
        p, g = ref["priority"], ref["guide"]
        ready, ids, _ = lab["open_bank"](lab["GUIDES"][g], prior["reporters"], width, p)
        for admitted in (0, 1):
            marks = ready.a.mask.copy()
            marks.fill(0)
            marks[ids[P]], marks[ids[S]] = 1, 2 * admitted
            clean = sphere.Settlement(replace(ready.a, mask=marks)).advance()
            for x in (P, *sphere.chart(P)):
                for dose in (0, 384, 768):
                    load = Counter([ids[P], ids[x]])
                    copy = sphere.reserve(clean, load + Counter({ids[P]: dose}))
                    sphere.advance_reserved(copy, load, limit=0)
                    sphere.advance_reserved(copy, {ids[P]: dose})
                    assert copy.settled and not copy.remaining
                    samples.append(
                        dict(
                            guide=g,
                            priority=p,
                            extra=x,
                            dose=dose,
                            mark=admitted,
                            probe=copy.words(ids[P]).tobytes().hex(),
                            source=copy.words(ids[S]).tobytes().hex(),
                        )
                    )
    return samples


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    assert __debug__
    samples = {str(w): record(w) for w in (5, 9)}
    raw = json.dumps(samples, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "echo-books.json.gz"
    if args.record:
        path.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("Verified all loaded marks and pulse controls.")
