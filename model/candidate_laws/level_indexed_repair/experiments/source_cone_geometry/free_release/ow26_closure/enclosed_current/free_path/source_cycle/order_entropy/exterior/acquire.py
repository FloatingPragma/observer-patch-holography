"""Read each boundary owner's complete ordinary journal, with two independent controls."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parents[1] / "acquire.py"))["LAB"]
READERS = (33, 65)


def measure(key, panel):
    seed, rev = map(int, key.split("/"))
    mesh = LAB["prepare"](2, seed=seed, reverse_priority=bool(rev))
    sites = panel["sites"]
    assert 7 == mesh.bea and sorted([0, *map(int, mesh.near[0])]) == sites
    active = np.zeros_like(mesh.active)
    active[sites] = True
    near = np.where(active[:, None] & active[mesh.near], mesh.near, mesh.sink).astype(
        np.int32
    )
    priority = np.full_like(mesh.priority, -1)
    for u in sites:
        peers = [int(v) for v in mesh.priority[u] if v >= 0 and active[v]]
        priority[u, : len(peers)] = peers
        assert (
            near[u].tolist() == panel["doors"][str(u)]
            and priority[u].tolist() == panel["incoming"][str(u)]
        )
    opening = replace(
        mesh,
        stock=active.astype(np.int32),
        mask=np.zeros_like(mesh.mask),
        near=near,
        priority=priority,
        active=active,
    )
    bank = LAB["Settlement"](opening).advance()

    def pay(bank, u):
        child = LAB["reserve"](bank, {u: 1})
        LAB["advance_reserved"](child, {u: 1})
        assert child.settled and not child.remaining and not child.mask.any()
        assert int(child.stock[mesh.sink]) == int(bank.stock[mesh.sink]) + 1
        return child

    def books(u):
        # The detector never sees a separator between the original two payments.
        return {str(h): list(u.journal(h)) for h in READERS}

    cases = []
    for payment in panel["sequence"]:
        phases = {}
        for arm, start, finish in (("early", 0, 7), ("late", 7, 0)):
            final = pay(pay(bank, start), finish)
            phases[arm] = {
                "ordinary": books(final),
                **{str(u): books(pay(final, u)) for u in READERS},
            }
        cases.append(phases)
        after = pay(bank, 0)
        assert all(
            after.words(h)[len(bank.words(h)) :].tobytes().hex()
            == payment["words"][str(h)]
            for h in sites
        )
        bank = after
    return cases


def main():
    old = json.loads(gzip.decompress((HERE.parents[1] / "books.json.gz").read_bytes()))
    result = {key: measure(key, panel) for key, panel in old.items()}
    raw = json.dumps(result, sort_keys=True, separators=(",", ":")).encode()
    p = HERE / "journals.json.gz"
    if sys.argv[1:]:
        with p.open("xb") as writer:
            writer.write(gzip.compress(raw, mtime=0))
    assert raw == gzip.decompress(p.read_bytes())
    print(
        "Verified 48 uninterrupted ordinary boundary pairs and 96 independent paid control pairs."
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions.")
    main()
