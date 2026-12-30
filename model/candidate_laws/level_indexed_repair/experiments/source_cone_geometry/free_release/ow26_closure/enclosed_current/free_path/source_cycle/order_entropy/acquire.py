"""Make the two sequentially paid exposures at every original source phase."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parent / "acquire.py"))["LAB"]


def make_opening(seed, reverse, panel):
    mesh = LAB["prepare"](2, seed=seed, reverse_priority=reverse)
    sites, sink = panel["sites"], panel["sink"]
    assert mesh.sink == sink and sites == [0, *sorted(map(int, mesh.near[0]))]
    active = np.zeros_like(mesh.active)
    active[sites] = True
    near = np.full_like(mesh.near, sink)
    priority = np.full_like(mesh.priority, -1)
    for u in sites:
        local_doors = [int(v) if active[v] else sink for v in mesh.near[u]]
        peers = [int(v) for v in mesh.priority[u] if v >= 0 and active[v]]
        near[u] = local_doors
        priority[u, : len(peers)] = peers
        assert near[u].tolist() == panel["doors"][str(u)]
        assert priority[u].tolist() == panel["incoming"][str(u)]
    return LAB["Settlement"](
        replace(
            mesh,
            active=active,
            near=near,
            priority=priority,
            stock=active.astype(np.int32),
            mask=np.zeros_like(mesh.mask),
        )
    ).advance()


def pay(bank, u, sites):
    assert bank.settled and not bank.mask.any()
    child = LAB["reserve"](bank, {u: 1})
    version = int(bank.credit[u] + bank.debit[u])
    prev = child.funding_log.get((u, version), ())
    LAB["advance_reserved"](child, {u: 1})
    assert child.funding_log[u, version] == prev + (1,)
    assert child.settled and not child.remaining
    assert not any(getattr(child, a).any() for a in ("mask", "page", "offer", "ack"))
    words = {
        str(h): child.words(h)[int(bank.credit[h] + bank.debit[h]) :].tobytes().hex()
        for h in sites
    }
    return child, dict(
        payer=u,
        units=1,
        words=words,
        loss=int(child.stock[bank.a.sink] - bank.stock[bank.a.sink]),
        credit=bank.credit[sites].tolist(),
        debit=bank.debit[sites].tolist(),
    )


def measure(seed, reverse, panel):
    bank = make_opening(seed, reverse, panel)
    sites = panel["sites"]
    out = []
    for i, original in enumerate(panel["sequence"]):
        shots, ends = {}, []
        for name, first, last in (("late", 7, 0), ("early", 0, 7)):
            midpoint, a = pay(bank, first, sites)
            end, b = pay(midpoint, last, sites)
            ends.append(end)
            shots[name] = [a, b]
        for field in ("stock", "hand", "sent", "credit", "debit", "mask", "start"):
            assert np.array_equal(getattr(ends[0], field), getattr(ends[1], field))
        assert shots["early"][0] == original
        assert shots["late"][0] == panel["cases"][i]["blank"]["probes"]["7"]
        assert shots["early"][1] == panel["cases"][i]["one"]["probes"]["7"]
        out.append(shots)
        bank, step = pay(bank, 0, sites)
        assert step == original
    return out


def main():
    old = json.loads(gzip.decompress((HERE.parent / "books.json.gz").read_bytes()))
    result = {}
    for key, panel in old.items():
        seed, reverse = map(int, key.split("/"))
        result[key] = measure(seed, bool(reverse), panel)
    raw = json.dumps(result, sort_keys=True, separators=(",", ":")).encode()
    p = HERE / "books.json.gz"
    if sys.argv[1:]:
        with p.open("xb") as writer:
            writer.write(gzip.compress(raw, mtime=0))
    assert raw == gzip.decompress(p.read_bytes())
    print("Verified the 48 two-grant exposures at the original 24 phase cuts.")


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions.")
    main()
