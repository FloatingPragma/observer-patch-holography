"""Read the three neighboring signed records after the last work unit leaves."""

from pathlib import Path
from runpy import run_path
import gzip
import json
import sys

HERE = Path(__file__).resolve().parent
OPS = run_path(str(HERE / "acquire.py"))
CORE, WORK, READER = (OPS[k] for k in ("CORE", "WORK", "READER"))


def acquire():
    entry = READER["load"](READER["UN"] / "seeds202.json.gz")["1480"]
    tail = entry["lastWalk"]
    op = WORK["prepare"](202, seed=1480)
    names = {2 * j + i: str(2 * h + i) for j, h in enumerate(op.names) for i in (0, 1)}
    ids = {v: k for k, v in names.items()}
    ring = {3048, 3227, 2877, 3225}
    gates = {247, 249, 251, 252, 253, 349, 782, len(tail)}
    enrolled = ring | {3046, 3432, 639}
    bank = CORE.reserve(WORK["Settlement"](op), enrolled)
    bank.advance(limit=entry["firstCut"])
    cuts = {}
    for i in range(len(tail) + 1):
        if i in gates:
            panel = set(ring)
            if i < len(tail):
                panel.add(ids[tail[i][0]])
            cuts[i] = {u: OPS["A"]["price"](bank, u) for u in sorted(panel)}
        if i == len(tail):
            break
        ticket = tail[i]
        u = ids[ticket[0]]
        before = int(bank.debit[u])
        while bank.debit[u] == before:
            bank.advance(limit=1)
        v = int(op.near[u, ticket[2] % 8])
        assert [
            names[u],
            names.get(v),
            int(bank.words(u)[-1]),
            None if v == op.sink else int(bank.words(v)[-1]),
            int(bank.debit[u]),
            None if v == op.sink else int(bank.credit[v]),
        ] == ticket
    bank.advance()
    assert bank.settled and int(bank.debit.sum()) == entry["issues"]
    return cuts


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions; --record creates missing books.")
    out = acquire()
    raw = json.dumps(out, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "trail.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("Matched the full seed 1480 walk through collection and eight paid panels.")
