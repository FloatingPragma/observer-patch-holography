"""Purchase four response columns after clearing each intact entry experiment."""

from dataclasses import replace
from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
E = run_path(str(HERE / "entries.py"))
LAB = run_path(str(HERE.parents[4] / "work_area/acquire.py"))["LAB"]


def settled(row, case):
    seed, reverse, kind, sites = case
    a = LAB["prepare"](2, seed=seed, reverse_priority=reverse)
    ids = list(sites)
    assert a.sink == 640 and a.active[ids].all()
    active = np.zeros_like(a.active)
    active[ids] = True
    near = np.full_like(a.near, 640)
    priority = np.full_like(a.priority, -1)
    near[ids] = row[3]
    priority[ids] = row[4]
    assert a.hand[ids].tolist() == row[5]
    stock = active.astype(np.int32)
    stock[ids[0]] += E["DEPTH"]
    mask = np.zeros_like(a.mask)
    mask[ids[0]] = 1
    bank = LAB["Settlement"](
        replace(a, active=active, near=near, priority=priority, stock=stock, mask=mask)
    ).advance()
    assert bank.settled and np.all(bank.mask[ids] == 1)
    assert [bank.words(u).tobytes().hex() for u in ids] == row[6]
    return bank


def buy(parent, sites, h, q, rev):
    grants = {h: q}
    b = LAB["reserve"](parent, grants)
    cut = parent.credit + parent.debit
    LAB["advance_reserved"](b, grants, reverse=rev)
    assert b.settled and not b.remaining and b.funding_log == {(h, int(cut[h])): (q,)}
    assert all(b.stock[u] == 1 for u in sites) and b.stock[640] - parent.stock[640] == q
    return [b.words(u)[cut[u] :].tobytes().hex() for u in sites]


def serial(parent, sites, rev):
    b = LAB["reserve"](parent, {7: 219})
    cut = parent.credit + parent.debit
    records = []
    for _ in range(219):
        version = int(b.credit[7] + b.debit[7])
        LAB["advance_reserved"](b, {7: 1}, reverse=rev)
        assert b.settled and b.funding_log[7, version] == (1,)
        assert all(b.stock[u] == 1 for u in sites)
        records.append(version - int(cut[7]))
    assert not b.remaining and b.stock[640] - parent.stock[640] == 219
    return [records, [b.words(u)[cut[u] :].tobytes().hex() for u in sites]]


def future():
    raw = decompress(E["OUT"].read_bytes())
    assert sha256(raw).hexdigest() == E["DIGEST"]
    rows = []
    for row, case in zip(json.loads(raw), E["cases"](), strict=True):
        seed, reverse, kind, sites = case
        parent = settled(row, case)
        trial = serial(parent, sites, False)
        assert trial == serial(parent, sites, True)
        rows.append([seed, reverse, kind, *trial])
    return json.dumps(rows, separators=(",", ":")).encode()


def capture(short):
    raw = decompress(E["OUT"].read_bytes())
    assert sha256(raw).hexdigest() == E["DIGEST"]
    panel = []
    for row, case in zip(json.loads(raw), E["cases"](), strict=True):
        seed, reverse, kind, sites = case
        if (kind == "short") != short:
            continue
        parent = settled(row, case)
        budget = {"full": 2521, "bare": 966, "short": 963}[kind]
        for q in (budget, budget - 1):
            for h in E["CORE"]:
                words = buy(parent, sites, h, q, False)
                assert buy(parent, sites, h, q, True) == words
                panel.append([seed, reverse, kind, q, h, words])
    return json.dumps(panel, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates the archive once.")
    for name, raw in (
        ("mixed", capture(False)),
        ("mixed_short", capture(True)),
        ("mixed_forward", future()),
    ):
        path = HERE / (name + ".json.gz")
        if sys.argv[1:] and not path.exists():
            with path.open("xb") as f:
                f.write(compress(raw, mtime=0))
        assert decompress(path.read_bytes()) == raw
        print(
            len(json.loads(raw)),
            "purchases at both traversals",
            sha256(raw).hexdigest(),
        )
