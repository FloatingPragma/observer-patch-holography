"""Challenge a cleared physical ring with two real launches per test source."""

from dataclasses import replace
from pathlib import Path
import gzip
import json
import runpy
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
PARENT = runpy.run_path(str(HERE.parent / "acquire.py"))
LAB = PARENT["sphere"]
RING, RIM = PARENT["RING"], PARENT["RIM"]
OLD = runpy.run_path(str(HERE.parents[2] / "charge/buried_target/read.py"))


def run(width):
    mesh, ids, initial = PARENT["apparatus"](width)
    physical = {i: h for h, i in ids.items()}
    ring_ids = [ids[u] for u in RING]
    ring_doors = [[list(RING + RIM).index(v) for v in LAB.chart(u)] for u in RING]
    enrolled = [h for h in OLD["OPENINGS"] if OLD["rooted"](h, ring_doors, -1)]
    sites = {}
    cases = {}
    unrooted = [h for h in OLD["OPENINGS"] if h not in set(enrolled)]
    for h in unrooted[::21] + enrolled[::16]:
        hand = mesh.hand.copy()
        hand[ring_ids] = h
        for u, b in zip(RING, RIM):
            hand[ids[b]] = (LAB.chart(b).index(u) + 1) % 3
        cold = LAB.Settlement(replace(mesh, hand=hand, stock=initial)).advance()
        assert cold.settled and not np.any(cold.debit + cold.credit)

        def pulse(bank, donors):
            counts = bank.credit + bank.debit
            funds = [ids[d] for d in donors]
            after = LAB.reserve(bank, funds)
            LAB.advance_reserved(after, funds)
            assert after.settled
            books = {}
            for j in np.flatnonzero(after.credit + after.debit != counts):
                u = physical[j]
                outgoing = list(LAB.chart(u))
                incoming = [physical[k] for k in after.priority[j] if k >= 0]
                assert set(incoming) == {v for v in outgoing if not LAB.drain(v // 2)}
                assert sites.setdefault(u, [outgoing, incoming]) == [outgoing, incoming]
                words = after.words(j)[counts[j] :].tobytes()
                for b in words:
                    if b < 3:
                        assert after.near[j, b] == (
                            mesh.sink
                            if LAB.drain(outgoing[b] // 2)
                            else ids[outgoing[b]]
                        ), (u, b, outgoing[b])
                books[u] = words.hex()
            return after, books

        def interrogate(bank):
            outputs = []
            for u in RING:
                first, one = pulse(bank, [u])
                _, two = pulse(first, [u])
                outputs.append([one, two])
            return outputs

        menu = [
            ("blank", ()),
            ("rim", (RIM[0],)),
            ("pair", RING[:2]),
            ("six", RING),
            *((str(i), (u,)) for i, u in enumerate(RING)),
        ]
        for name, donors in menu:
            after, records = pulse(cold, donors)
            cases["".join(map(str, h)) + "/" + name] = [records, interrogate(after)]
    # A live forty-grant continuation, with all boundary stations free to respond.
    long_run = []
    after = cold
    for _ in range(40):
        after, frame = pulse(after, [RING[0]])
        long_run.append(frame)
    return dict(
        ring=RING, rim=RIM, roster=sites, cases=cases, longOpening=h, longRun=long_run
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    data = run(5)
    assert data == run(8)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if "--record" in sys.argv and not path.exists():
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(
        "Unmarked science, double-probe trials and 40 ordinary grants match on both collars."
    )
