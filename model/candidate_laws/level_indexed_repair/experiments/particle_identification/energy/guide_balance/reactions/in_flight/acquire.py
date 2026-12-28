"""Acquire local supplemental payments with unchanged complete-sphere contacts."""

import argparse
from dataclasses import replace
import gzip
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
GUIDE = HERE.parents[1]
sys.path.insert(0, str(GUIDE))
from measure import fixture, whole

TRIGGER = {2000: 2007, 1833: 2000, 1896: 1903}
PLACEMENTS = {"silent": (), "gates": (2007, 1903, 1967), "joins": (2004, 1900, 1964)}
INSTRUMENTS = {
    "off": (),
    "2000": (2000,),
    "1833": (1833,),
    "1896": (1896,),
    "both": (2000, 1896),
}


def opening(guide, markers, collar):
    _, support, ready = fixture(2000)
    for path in guide["leads"].values():
        support.update(path)
        for u, v in zip(path, path[1:]):
            ready[u] = whole.chart(u).index(v)
    for _ in range(collar):
        support |= {
            v for u in support for v in whole.chart(u) if not whole.drain(v // 2)
        }
    mesh = whole.native_map(support)
    ids = {2 * h + s: 2 * i + s for i, h in enumerate(mesh.names) for s in (0, 1)}
    stock, hand, mask = mesh.stock.copy(), mesh.hand.copy(), mesh.mask.copy()
    stock[ids[1841]] = 0
    for u, door in ready.items():
        hand[ids[u]] = door
    for i, u in enumerate(markers):
        assert mask[ids[u]] == 0
        mask[ids[u]] = 1 << i
    bank = whole.Settlement(replace(mesh, stock=stock, hand=hand, mask=mask)).advance()
    return bank, ids


def sizes(b, ids):
    return {
        str(u): int(b.credit[i] + b.debit[i])
        for u, i in ids.items()
        if b.credit[i] + b.debit[i]
    }


def pages(b, ids):
    assert b.stock[b.a.sink] == 0
    physical = {i: u for u, i in ids.items()}
    books = {}
    for i in np.flatnonzero(b.credit + b.debit):
        u = physical[i]
        for side, v in enumerate(whole.chart(u)):
            dest = int(b.a.near[i, side])
            if whole.drain(v // 2):
                assert dest == b.a.sink
            else:
                assert dest != b.a.sink and physical[dest] == v
        assert tuple(
            physical[int(j)] for j in b.priority[i] if j >= 0
        ) == whole.priorities(u)
        books[str(u)] = b.words(i).tobytes().hex()
    return books


def expose(base, ids, batches, instrument, late=False):
    enrolled = tuple(instrument)
    total_science = sum(map(len, batches))
    all_sites = [u for batch in batches for u in batch] + list(enrolled)
    b = whole.reserve(base, [ids[u] for u in all_sites])
    funded_batches = 0
    events, pending, source_cuts = {}, set(), {}
    heard = {}
    first_capture = None
    for _ in range(180):
        for u in list(pending):
            if b.debit[ids[u]] > events[u]["debits"]:
                events[u]["end"] = int(b.credit[ids[u]] + b.debit[ids[u]])
                pending.remove(u)
        if (
            total_science
            and b.credit[ids[1841]] >= total_science
            and first_capture is None
        ):
            first_capture = sizes(b, ids)
        if funded_batches < len(batches) and (
            not funded_batches or b.credit[ids[1841]]
        ):
            grant = [ids[u] for u in batches[funded_batches]]
            for u, i in zip(batches[funded_batches], grant):
                source_cuts[u] = int(b.credit[i] + b.debit[i])
            whole.advance_reserved(b, grant, limit=0)
            funded_batches += 1
        doses = []
        for u, payer in TRIGGER.items():
            code = whole.priorities(u).index(payer) + 3
            if u not in heard and any(w % 8 == code for w in b.words(ids[u])):
                heard[u] = sizes(b, ids)
            if u in events or u not in enrolled:
                continue
            if (late and first_capture is not None) or (not late and u in heard):
                events[u] = {"cut": sizes(b, ids), "debits": int(b.debit[ids[u]])}
                doses.append(ids[u])
                pending.add(u)
        if doses:
            whole.advance_reserved(b, doses, limit=0)
        if (
            not pending
            and funded_batches == len(batches)
            and (not total_science or first_capture is not None)
        ):
            break
        assert not b.settled, (batches, enrolled, events)
        whole.advance_reserved(b, limit=1)
    else:
        raise RuntimeError((batches, enrolled, late))
    return {
        "pages": pages(b, ids),
        "heard": heard,
        "grants": events,
        "sources": source_cuts,
        "capture": first_capture or {},
    }


def standard(base, ids, u, prior, dose):
    b = whole.reserve(base, [ids[u]] * (prior + dose))
    if prior:
        whole.advance_reserved(b, [ids[u]], limit=0)
        while not b.debit[ids[u]]:
            whole.advance_reserved(b, limit=1)
    cut = sizes(b, ids)
    whole.advance_reserved(b, [ids[u]] * dose, limit=0)
    while b.debit[ids[u]] == prior:
        whole.advance_reserved(b, limit=1)
    return {"cut": cut, "pages": pages(b, ids)}


def run(collar):
    guides = json.loads(gzip.decompress((GUIDE / "books.json.gz").read_bytes()))
    archive, roster = {"cases": {}, "standards": {}}, {}
    for name, guide in guides.items():
        cases = {
            k: row["funding"]
            for k, row in guide["cases"].items()
            if k == "sham" or k.startswith(("solo/0/", "solo/2/", "0,2/"))
        }
        for placement, marks in PLACEMENTS.items():
            base, ids = opening(guide, marks, collar)
            group = {}
            for k, batches in cases.items():
                group[k] = {
                    label: expose(base, ids, batches, enrolled)
                    for label, enrolled in INSTRUMENTS.items()
                }
                if k.startswith("0,2"):
                    group[k]["after"] = expose(
                        base, ids, batches, (2000, 1896), late=True
                    )
            archive["cases"][f"{name}/{placement}"] = group
            if name == "short" and placement == "silent":
                archive["standards"] = {
                    f"{u}/{prior}/{dose}": standard(base, ids, u, prior, dose)
                    for u in TRIGGER
                    for prior in (0, 1)
                    for dose in (1, 2)
                }
    rows = [
        row
        for group in archive["cases"].values()
        for case in group.values()
        for row in case.values()
    ] + list(archive["standards"].values())
    for row in rows:
        for u in row["pages"]:
            roster[u] = [list(whole.chart(int(u))), list(whole.priorities(int(u)))]
    archive["aperture"] = roster
    return archive


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    parser.add_argument("--collar", type=int, default=3)
    args = parser.parse_args()
    raw = json.dumps(run(args.collar), sort_keys=True, separators=(",", ":")).encode()
    target = HERE / "books.json.gz"
    if args.record:
        target.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(target.read_bytes()) == raw
    print(
        "In-flight payments, silent and marked guides, and direct work standards reproduced."
    )
