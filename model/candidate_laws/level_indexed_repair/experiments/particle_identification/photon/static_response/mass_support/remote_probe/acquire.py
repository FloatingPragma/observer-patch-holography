"""Drive three translated source profiles and read the opposite working contact."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
STATIC = HERE.parents[1]
LAB = run_path(str(STATIC / "target_work/balanced_sources/acquire.py"))
S, SERVICE = LAB["S"], LAB["SERVICE"]
SMALL = run_path(str(STATIC / "small.py"))["SMALL"]


def setup(level, width):
    file = "small.json.gz" if level == 1 else "books.json.gz"
    prior = json.loads(gzip.decompress((STATIC / file).read_bytes()))
    if level == 1:
        mesh = SMALL["prepare"](1, placement=1, stock=1)
        ids = {i: i for i in range(mesh.sink)}
    else:
        mesh, ids, _ = LAB["LAB"]["apparatus"](width)
    return mesh, ids, prior


def acquire(level, width):
    mesh, ids, prior = setup(level, width)
    sites = prior["sites"]
    indices = [ids[u] for u in sites]
    ballast = next(
        u
        for u in prior["chart"][str(sites[12])][0]
        if u not in sites and u in ids and mesh.active[ids[u]]
    )
    hands = np.zeros_like(mesh.hand)
    hands[indices[:12]] = prior["initial"]
    for i, station in enumerate(indices[12:]):
        hands[station] = mesh.near[station].tolist().index(indices[6 + i // 2])
    chart = prior["chart"]
    for i, site in enumerate(sites):
        for door, v in enumerate(chart[str(site)][0]):
            if v in sites:
                assert mesh.near[indices[i], door] == ids[v]
        for slot, v in enumerate(chart[str(site)][1]):
            if v in sites:
                assert mesh.priority[indices[i], slot] == ids[v]

    panels = {}
    for boundary, active_count in (("return", 12), ("hold", 6)):
        stock = np.zeros_like(mesh.stock)
        stock[indices[:active_count]] = 1
        cold = S.Settlement(
            replace(mesh, stock=stock, hand=hands, mask=np.zeros_like(mesh.mask))
        ).advance()
        assert cold.settled and not len(cold.tape)
        for backward in (False, True):
            active = indices[:active_count]
            if backward:
                active = active[::-1]
            for pair in (False, True):
                for pattern in ("off", "base", "2", "3", "4"):
                    grants = [0 if pattern == "off" else 160] * 6
                    spare = 80 if pattern == "base" else 0
                    if pattern.isdigit():
                        j = int(pattern)
                        grants[j] += 320
                        grants[(j - 1) % 6] -= 120
                        grants[(j + 1) % 6] -= 120
                    if pair:
                        grants[3] += 1
                        grants[4] += 1
                    funds = dict(zip(indices[:6], grants, strict=True))
                    funds[ids[ballast]] = spare
                    bank = S.reserve(cold, funds)
                    S.advance_reserved(bank, funds, limit=0)
                    while True:
                        turns = [
                            u
                            for u in active
                            for _ in range(min(3, int(bank.stock[u]) - 1))
                        ]
                        if not turns:
                            break
                        assert SERVICE["mounted"](bank, turns) == 0
                    books = {
                        str(u): bank.words(i).tobytes().hex()
                        for u, i in zip(sites, indices, strict=True)
                        if bank.credit[i] or bank.debit[i]
                    }
                    assert sum(len(v) // 2 for v in books.values()) == int(
                        bank.credit.sum() + bank.debit.sum()
                    )
                    bids = {}
                    if pattern == "off":
                        for n in range(6, 12) if boundary == "hold" else range(12, 24):
                            u = indices[n]
                            copy = S.reserve(bank, [u] * 2)
                            for cost in range(3):
                                door = int(copy.hand[u])
                                old = SERVICE["counts"](copy)
                                status = SERVICE["mounted"](copy, [u])
                                if status == 0:
                                    v = int(mesh.near[u, door])
                                    bids[str(sites[n])] = [
                                        cost,
                                        int(copy.words(u)[-1]),
                                        sites[indices.index(v)],
                                        int(copy.words(v)[-1]),
                                        int(copy.credit[v]),
                                    ]
                                    break
                                assert status == 8 and not SERVICE["delta"](copy, old)
                                S.advance_reserved(copy, [u], limit=0)
                            assert str(sites[n]) in bids
                    key = f"{boundary}/{int(backward)}/{int(pair)}/{pattern}"
                    panels[key] = dict(
                        grants=grants, ballast=spare, books=books, bids=bids
                    )
    return dict(
        sites=sites,
        ballast_site=ballast,
        chart=chart,
        hand=[int(hands[i]) for i in indices],
        panels=panels,
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    small, large = acquire(1, 0), acquire(202, 4)
    assert large == acquire(202, 6)
    archive = HERE / "books.json.gz"
    raw = json.dumps(
        {"1": small, "202": large}, sort_keys=True, separators=(",", ":")
    ).encode()
    if sys.argv[1:] and not archive.exists():
        with archive.open("xb") as dest:
            dest.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(archive.read_bytes()) == raw
    print("40 source exposures and terminal-bid controls per mounting reproduced.")
