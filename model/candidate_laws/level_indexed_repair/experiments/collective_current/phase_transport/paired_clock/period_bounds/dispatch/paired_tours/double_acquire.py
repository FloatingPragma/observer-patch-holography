"""Acquire all direct acknowledgements on each two-reply order."""

from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
D = run_path(str(HERE / "double.py"))
A = run_path(str(HERE / "peer_acquire.py"))
B = run_path(str(D["T"]["DESIGN"]["CLOCK"] / "peer/acquire.py"))
N, W, P, Z = D["CREW"]
RIG = B["RIG"]


def trial(base, peer, row, schedule):
    tickets, grants = schedule
    cap = len(tickets) + 100
    bank = RIG["LAB"]["clone"](base.b, base.ids, space=cap, roster=list(map(int, row["words"])))
    bank.front = np.pad(bank.front, ((0, 0), (0, cap)))
    lab = RIG["LAB"]["Lab"](bank, base.ids)
    assert not bank.mask.any()
    actions, confirms, n = [], [], bytearray()
    for i, (u, v, out, inc, _, credit) in enumerate(tickets):
        if i in grants:
            actions.extend((-lab.ids[grants[i]]-1, 1))
        actions.append(lab.ids[u])
        if u == N:
            n.append(out)
        elif v == N:
            n.append(inc)
        if v == peer:
            lab.command(actions)
            actions.clear()
            assert u == N and bank.credit[lab.ids[peer]] == credit
            confirms.append(int(bank.direct[3]))
    lab.command(actions)
    assert RIG["snapshot"](lab) == row["end"]
    for key, word in row["words"].items():
        u = int(key)
        actual = bank.words(lab.ids[u])[sum(row["offsets"][key]):].tobytes()
        assert actual == (n if u == N else bytes.fromhex(word))
    leaf = bank.front[1, 1:bank.credit[lab.ids[peer]]]
    home = bank.front[0, 1:bank.credit[0]]
    return [np.diff(a, prepend=0).tolist() for a in (leaf, confirms, home)]


def acquire():
    row, _, ledger = D["baseline"]()
    sites = D["changes"](ledger)
    orders = [D["plan"](ledger, sites, rev) for rev in (False, True)]
    results = {}
    for label in ("5/1", "6/-1"):
        runs = [{}, {}]
        for peer in (W, P, Z):
            base = A["launch"](peer, label, RIG, B["register"])
            for run, schedule in zip(runs, orders, strict=True):
                run[str(peer)] = trial(base, peer, row, schedule)
            print(label, peer, "same marks and acks", runs[0][str(peer)][:2] == runs[1][str(peer)][:2],
                  flush=True)
        results[label] = runs
    return json.dumps(results, sort_keys=True, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use assertions. --record writes a new archive.")
    path = HERE / "double.json.gz"
    raw = acquire()
    if sys.argv[1:]:
        with path.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
    print(sha256(raw).hexdigest())
