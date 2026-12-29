"""Interchange two physical working bonds at the measured gates of one natural flight."""

from collections import Counter
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE.parents[1] / "acquire.py"))
CORE, WORK, RECORD = (BASE[k] for k in ("CORE", "WORK", "READER"))
BONDS = ((3225, 3048), (3046, 2875))
WATCH = tuple(u for pair in BONDS for u in pair)
DOSES = (1, 128, 512)


def acquire(biased=False):
    entry = RECORD["load"](RECORD["UN"] / "seeds202.json.gz")["1480"]
    mesh = WORK["prepare"](202, seed=1480)
    names = [str(2 * h + lane) for h in mesh.names for lane in (0, 1)]
    ids = {v: u for u, v in enumerate(names)}
    sites = np.flatnonzero(mesh.active).tolist()
    bank = WORK["Settlement"](mesh)
    bank.advance(limit=entry["firstCut"])
    records = {}
    for j, raw in enumerate(entry["lastWalk"]):
        owner = ids[raw[0]]
        if j in ((253, 254) if biased else (247, 251, 253, 254)):
            assert (np.flatnonzero(bank.stock[:-1] > 1).tolist(), bank.stock[owner]) == ([owner], 2)
            assert bank.stock[sites].sum() == len(sites) + 1
            prior = {u: [int(bank.debit[u]), int(bank.credit[u])] for u in WATCH}
            panel = {}
            if biased:
                programs = [(u, dose, keep) for u in BONDS[0] for dose in (128, 512)
                            for keep in (False, True)]
            elif j in (247, 251):
                programs = [(u, dose, True) for u in WATCH for dose in DOSES]
            else:
                programs = [(u, 128, keep) for keep in (False, True) for u in BONDS[0]]
                programs += [(owner, 0, keep) for keep in (False, True)]
            for source, dose, keep in programs:
                grants = Counter({source: dose}) if dose else Counter()
                if biased:
                    grants[2388] += dose
                child = CORE.reserve(bank, grants + Counter({owner: 1}))
                if not keep:
                    child.stock[owner] -= 1
                    child.stock[mesh.sink] += 1
                CORE.advance_reserved(child, grants)
                assert child.settled and np.all(child.stock[sites] == 1)
                assert child.stock[mesh.sink] == bank.stock[mesh.sink] + grants.total() + 1
                sent = child.sent[sites] - bank.sent[sites]
                assert sent.min() >= 0 and sent.max() <= 2**32 - 1
                pages = {}
                for u in WATCH:
                    before = sum(prior[u])
                    pages[u] = child.words(u)[before:].tobytes().hex()
                panel[f"{source}/{dose}/{int(keep)}"] = dict(
                    paid=sent.astype("<u4").tobytes().hex(), local=pages)
            records[j] = dict(owner=owner, gate=entry["lastWalk"][j - 1],
                              before=prior, hand=bank.hand[sites].tolist(), panel=panel)
            print("Measured at", j, "on receipt", int(bank.credit[owner]), flush=True)
        if j == 254:
            break
        before = int(bank.debit[owner])
        while int(bank.debit[owner]) == before:
            bank.advance(limit=1)
        v = ids[raw[1]]
        assert raw == [names[owner], names[v], int(bank.words(owner)[-1]),
                       int(bank.words(v)[-1]), int(bank.debit[owner]), int(bank.credit[v])]
    return dict(sites=sites, gates=records)


if __name__ == "__main__":
    options = set(sys.argv[1:])
    if not __debug__ or options - {"--biased", "--record"}:
        raise SystemExit("Enable assertions. --biased tests the reversal. --record creates a missing archive.")
    biased = "--biased" in options
    raw = json.dumps(acquire(biased), separators=(",", ":"), sort_keys=True).encode()
    archive = HERE / ("biased.json.gz" if biased else "books.json.gz")
    if "--record" in options and not archive.exists():
        with archive.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(archive.read_bytes()) == raw
    print("Matched all two-ended experiments and all four natural gates.")
