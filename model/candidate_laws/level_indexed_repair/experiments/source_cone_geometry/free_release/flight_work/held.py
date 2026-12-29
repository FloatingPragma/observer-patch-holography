"""Make one prospective addressed-work comparison on a new final free flight."""

import argparse
import gzip
import json
from pathlib import Path
from runpy import run_path

import numpy as np


HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "acquire.py"))


def acquire():
    base = LAB["BASE"]
    op = base["prepare"](202, seed=1493)
    bank = LAB["solitary"](op)
    holders = np.flatnonzero(bank.stock[:op.sink] >= 2)
    assert len(holders) == 1 and bank.stock[holders[0]] == 2
    u = int(holders[0])
    ids = {base["name"](op, j): j for j in range(op.sink)}
    panels, ports, path = [], {}, []
    enrolled = set()

    def compact(ticket):
        a, b, *tail = ticket
        return [ids[a], ids.get(b), *tail]

    def register(h):
        if str(h) not in ports:
            doors = [None if n == op.sink else int(n) for n in op.near[h]]
            ports[str(h)] = [doors, [int(n) for n in op.priority[h] if n >= 0],
                             [n is not None and bool(op.active[n]) for n in doors]]
        return ports[str(h)]

    while u is not None:
        ticket = LAB["issue"](bank, u)
        path.append(ticket)
        register(u)
        v = ticket[1]
        if v is not None:
            doors, _, working = register(v)
            if len(enrolled) < 12 and v not in enrolled and u in doors and all(working):
                bids = LAB["bids"](bank, v, compact)
                for q in bids:
                    for _, receiver, *_ in q:
                        register(receiver)
                panels.append(dict(offset=len(path) - 1, bids=bids))
                enrolled.add(v)
        u = v
    bank.advance()
    assert bank.settled
    return dict(seed=1493, path=path, ports=ports, panels=panels)


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        raise SystemExit("Enable assertions.")
    data = acquire()
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "held.json.gz"
    if args.record:
        tmp = path.with_suffix(".tmp")
        tmp.write_bytes(gzip.compress(raw, mtime=0))
        tmp.replace(path)
    assert gzip.decompress(path.read_bytes()) == raw
    print(len(data["panels"]), "eligible gates in", len(data["path"]), "free payments.")
