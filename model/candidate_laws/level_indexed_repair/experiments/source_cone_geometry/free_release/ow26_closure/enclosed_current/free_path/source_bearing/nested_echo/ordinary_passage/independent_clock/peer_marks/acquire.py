"""Aim the existing native peer-mark reporters at matched physical homes."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
PASSAGE = run_path(str(HERE.parents[1] / "acquire.py"))
LAB = PASSAGE["LAB"]
A = LAB["A"]
WORDS = LAB["PAY"]["words"]


def mounted(peer):
    mesh = A["prepare"](202, seed=1477)
    residents = np.zeros_like(mesh.stock)
    residents[list(A["layers"](mesh))] = 1
    # Swap both register lanes of two whole triangles. This involution maps
    # old to stored and stored to old. Working and collector ports keep order.
    perm = np.arange(mesh.sink + 1, dtype=np.int32)
    perm[:2], perm[peer:peer+2] = perm[peer:peer+2].copy(), perm[:2].copy()
    priority = mesh.priority[perm]
    changed = replace(
        mesh, names=[mesh.names[i//2] for i in perm[:-1:2]], bea=int(perm[35]),
        sources=[int(perm[h]) for h in mesh.sources],
        near=perm[mesh.near[perm]], priority=np.where(priority < 0, -1, perm[priority]),
        stock=residents[perm], hand=mesh.hand[perm], active=mesh.active[perm],
        mask=np.zeros_like(mesh.mask),
    )
    assert changed.address(0) == mesh.address(peer)
    assert all(changed.address(int(perm[h])) == mesh.address(h) for h in range(mesh.sink))
    assert mesh.fallback_collector is None
    return A["Settlement"](changed).advance(), perm


def physical(pages, perm):
    return {str(int(perm[int(k)])): tape for k,tape in pages.items()}


def capture(peer, pilot, reverse):
    blank, perm = mounted(peer)
    opening, source = LAB["FLIGHT"]["shot"](blank, int(perm[5]), 96, reverse=reverse)
    funds = [int(perm[9])] + ([int(perm[35])] if pilot else [])
    bank = A["reserve"](opening, funds)
    old_pages = bank.credit + bank.debit
    old_grants = {k:len(v) for k,v in bank.funding_log.items()}
    A["advance_reserved"](bank, [int(perm[9])], limit=0)
    if pilot:
        trigger = bank.a.bea
        while True:
            prefix = bank.words(trigger)[old_pages[trigger]:].tolist()
            if prefix == [3,2]:
                break
            assert prefix == [3,2][:len(prefix)] and not bank.settled
            bank.advance(limit=1, reverse=reverse)
        A["advance_reserved"](bank, [trigger], limit=0)
    bank.advance(reverse=reverse)
    assert bank.settled and not bank.remaining
    funding = {}
    for (home, i), amounts in bank.funding_log.items():
        new = amounts[old_grants.get((home,i),0):]
        if new:
            funding.setdefault(str(int(perm[home])), []).append([i-int(old_pages[home]),*new])
    journals = {}
    for u in [35, peer]:
        h = int(perm[u])
        journals[str(u)] = [
            {k:entry[k] for k in ("owner","peer","version","contact","clock","latestForeignCredit")}
            for entry in bank.journal(h)
            if entry["kind"] == "credit" and entry["version"] > int(old_pages[h])
        ]
    return dict(source=physical(source, perm), flight=physical(WORDS(bank,old_pages),perm),
                grants=funding, journals=journals)


def main():
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record writes the new books once.")
    # Replay the original, unpermuted opening with the original designated
    # reporters as a separate mounting control, including the source replay.
    ordinary = json.loads(gzip.decompress((HERE.parents[1] / "books.json.gz").read_bytes()))
    original = LAB["opening"]()
    for label, trigger in (("blank", None), ("passage", (35,[3,2]))):
        for reverse in (False,True):
            assert PASSAGE["acquire"](original,trigger,reverse) == ordinary[label]
    data = {}
    for peer in (52,56,0):
        for pilot in (False,True):
            rec = capture(peer,pilot,False)
            assert rec == capture(peer,pilot,True)
            data[f"{peer}/{int(pilot)}"] = rec
    raw = json.dumps(data,sort_keys=True,separators=(",",":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as f:
            f.write(gzip.compress(raw,mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("Reproduced 6 in-flight and blank reporter placements in both native service orders.")


if __name__ == "__main__":
    main()
