"""Clock one issued unit without letting the clock fund a second science issue."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
TURN = run_path(str(HERE.parent / "impulse_cycle" / "acquire.py"))
P = TURN["physics"]
pages, reserve, advance = TURN["pages"], TURN["reserve"], TURN["advance"]
STORES = (1603, 189)
PILOTS = {1950: 1945, 1947: 1930, 417: 422}
PERIODS = 36


def openings(width, sense=1):
    reference, _, closing = TURN["design"]["find"]()
    guides = TURN["design"]["base"]
    aperture = set(reference + closing) | {164, *STORES}
    for guide in guides.values():
        aperture.update(guide)
    working = aperture | {v for u in aperture for v in P["chart"](u)}
    watched = working | {v for u in working for v in P["chart"](u)}
    nodes = set(watched)
    for _ in range(width - 2):
        nodes.update({v for u in nodes for v in P["chart"](u)})
    mesh = P["native_map"](nodes)
    loc = {2 * h + k: 2 * i + k for i, h in enumerate(mesh.names) for k in (0, 1)}
    for sector in (4, 2):
        original = TURN["prepare"](mesh, loc, guides[sector, sense], "vacant")
        stock = original.a.stock.copy()
        assert stock[loc[189]] == 1
        stock[loc[189]] -= 1
        stock[mesh.sink] += 1
        base = P["Settlement"](replace(original.a, stock=stock)).advance()
        for mask in range(4):
            funds = {loc[h]: 1 for i, h in enumerate(STORES) if mask & (1 << i)}
            bank = reserve(base, funds)
            advance(bank, funds)
            assert not pages(bank, loc)
            for target in STORES:
                if target == 189:
                    for _ in range(2):
                        bank = TURN["discharge"](bank, loc, 164)
                assert P["chart"](164)[bank.hand[loc[164]]] == target
                yield (
                    f"{sector}/{mask}/{target}",
                    bank,
                    loc,
                    sorted(working),
                    sorted(watched),
                )


def pulse(bank, loc, tick, live):
    # Spare capacity permits closing the live record at the returning receipt.
    grants = {loc[1950]: int(live)}
    if tick:
        for motor in PILOTS.values():
            i = loc[motor]
            grants[i] = 3 * PERIODS + 1 - int(bank.stock[i])
    trial = reserve(bank, {**grants, loc[1950]: 2})
    advance(trial, grants, limit=0)
    prefix = pages(bank, loc)
    launch = loc[1950]
    counter = 0
    while not trial.settled:
        # Hold the grant until the requested pilot mark. Park the returned unit.
        stop = counter < tick or trial.debit[launch] > bank.debit[launch]
        held = max(0, int(trial.stock[launch]) - 1) if stop else 0
        trial.stock[launch] -= held
        trial.stock[trial.a.sink] += held
        before = trial.debit.copy()
        advance(trial, limit=1)
        trial.stock[launch] += held
        trial.stock[trial.a.sink] -= held
        if tick:
            for motor in PILOTS.values():
                i = loc[motor]
                count = int(trial.debit[i] - before[i])
                if not count:
                    continue
                assert count == 3
                for receiver in P["chart"](motor):
                    trial.stock[loc[receiver]] -= 1
                    trial.stock[trial.a.sink] += 1
                    counter += int(receiver == 1950)
    assert counter == (PERIODS if tick else 0)
    assert trial.stock.sum() == bank.stock.sum() + sum(grants.values())
    return TURN["increments"](prefix, pages(trial, loc))


def acquire(width):
    data = {}
    for key, bank, loc, _, _ in openings(width):
        shots = {str(t): pulse(bank, loc, t, True) for t in (0, 2, 5, 8)}
        data[key] = dict(
            bids={str(h): TURN["assay"](bank, loc, h) for h in STORES},
            commands=pages(bank, loc),
            shots=shots,
            quiet=pulse(bank, loc, 2, False),
        )
    return data


def archive(name, data, directory=HERE):
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = directory / (name + ".json.gz")
    if sys.argv[1:] == ["--record"]:
        with path.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert raw == gzip.decompress(path.read_bytes())
    print(name, len(data), "panels verified")


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use enabled assertions. --record creates a new archive.")
    books = acquire(2)
    assert books == acquire(3)
    archive("clocks", books)
