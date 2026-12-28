"""Equal-budget free releases and postcapture shutters on the three-trap opening."""

import argparse
from dataclasses import replace
import gzip
from itertools import combinations_with_replacement
import json
from pathlib import Path
import runpy

import numpy as np

HERE = Path(__file__).resolve().parent
PARTICLES = HERE.parents[2] / "experiments/particle_identification"
LAB = runpy.run_path(str(PARTICLES / "outlets/three_captures/acquire.py"))
mounted = runpy.run_path(
    str(PARTICLES / "matter/signed/repeated_incidence/acquire.py")
)["mounted"]
mounting, Settlement, reserve, advance, snapshot, books, pages = (
    LAB[k]
    for k in (
        "mounting",
        "Settlement",
        "reserve",
        "advance_reserved",
        "snapshot",
        "books",
        "original_pages",
    )
)


def run(width):
    result = {}
    for priority in (0, 1):
        mesh, ids, sites = mounting(1841, 0, width, bool(priority), True)
        hub = sites["hub"]
        inputs, relays, traps, tasks = (
            sites[k] for k in ("inputs", "relays", "traps", "tasks")
        )
        for marked in (0, 1):
            cold = Settlement(
                mesh if marked else replace(mesh, mask=np.zeros_like(mesh.mask))
            ).advance()
            assert cold.settled and not snapshot(cold).any()
            roster = {}

            def post(bank, grants):
                local = [ids[u] for u in grants]
                cp = reserve(bank, local)
                advance(cp, local, limit=0)
                return cp

            def pay(bank, stations):
                before = snapshot(bank)
                assert mounted(bank, [ids[u] for u in stations]) == 0
                return books(bank, before, roster)

            def clear(bank):
                before = snapshot(bank)
                bank.advance()
                assert bank.settled and bank.stock[bank.a.sink] == 0
                return books(bank, before, roster)

            def inspect(bank):
                cp = post(bank, traps)
                trials = []
                for u in traps:
                    before = snapshot(cp)
                    status = int(mounted(cp, [ids[u]]))
                    assert status in (0, 8)
                    trials.append([status, books(cp, before, roster)])
                return dict(trials=trials, original=pages(cp, ids, tasks))

            free = []
            for n in range(4):
                for donors in combinations_with_replacement([*inputs, *relays, hub], n):
                    bank = post(cold, donors)
                    flight = clear(bank)
                    free.append(
                        dict(donors=donors, flight=flight, detector=inspect(bank))
                    )
            held = []
            if marked:
                for dose in range(4, 13):
                    bank = post(cold, [inputs[0]] * dose)
                    flight = clear(bank)
                    held.append(
                        dict(
                            donors=[inputs[0]] * dose,
                            flight=flight,
                            detector=inspect(bank),
                        )
                    )

            gated = []
            for k in range(4):
                grants = [hub] * k + inputs[k:]
                bank = post(cold, grants)
                priming = pay(bank, [hub] * k + inputs[k:])
                capture = pay(bank, relays)
                payout = pay(bank, [hub] * 3)
                before = snapshot(bank)
                assert mounted(bank, [ids[hub]]) == 8
                assert not books(bank, before, roster)
                branches = []
                for mask in range(8):
                    cp = reserve(bank, [])
                    gated_pay = pay(
                        cp, [u for j, u in enumerate(relays) if mask & (1 << j)]
                    )
                    early = inspect(cp)
                    resumed = clear(cp)
                    branches.append(
                        dict(
                            gated=gated_pay,
                            early=early,
                            resumed=resumed,
                            late=inspect(cp),
                        )
                    )
                    if mask == 7:
                        probes = []
                        for u in (hub, inputs[0]):
                            sham = reserve(cp, [])
                            start = snapshot(sham)
                            assert mounted(sham, [ids[u]]) == 8 and not books(
                                sham, start, roster
                            )
                            funded = post(cp, [u])
                            probes.append(
                                dict(payer=u, sham=8, payment=pay(funded, [u]))
                            )
                gated.append(
                    dict(
                        grants=grants,
                        priming=priming,
                        capture=capture,
                        payout=payout,
                        refusal=8,
                        branches=branches,
                        probes=probes,
                    )
                )
            result[f"{priority}/{marked}"] = dict(
                roster=roster, sites=sites, free=free, gated=gated, held=held
            )
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--record", action="store_true")
    if not __debug__:
        parser.error("Enable assertions")
    data = run(3)
    assert data == run(5)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if parser.parse_args().record:
        with path.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(
        "480 free preparations, 18 higher-dose controls and 128 postcapture settings reproduced on two collars."
    )
