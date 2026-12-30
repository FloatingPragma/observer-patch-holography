"""Drive an ordinary paid reference beside the same five-station free flight."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
E = run_path(str(HERE.parent / "acquire.py"))
A, F = E["A"], E["F"]
LAW = next(p for p in HERE.parents if p.name == "level_indexed_repair")
pay = run_path(str(LAW / "experiments/particle_identification/photon/loss/acquire.py"))[
    "attempt"
]
SCIENCE = (1, 2, 4, 6)


def opening():
    mesh = A["prepare"](202, seed=1477)
    stock = np.zeros_like(mesh.stock)
    stock[list(A["layers"](mesh))] = 1
    cold = A["Settlement"](
        replace(mesh, stock=stock, mask=np.zeros_like(mesh.mask))
    ).advance()
    base, pulse = F["shot"](cold, 0, 96)
    original = F["load"](HERE.parents[3] / "books.json.gz")["202/1477"]
    assert base.settled and pulse == original["books"]["central/96"]
    return base


def trial(base, relay, launch, science, rev, full=True, extended=False):
    sink = base.a.sink

    def posts(u):
        return list(map(int, base.a.near[u]))

    driver = min(set(posts(relay)) - {sink, *SCIENCE})
    assert driver not in SCIENCE and 1 in posts(relay)
    assert base.stock[driver] == base.stock[relay] == base.stock[1] == 1
    nturns = (3 if extended else 1) * (launch + 4)
    reserved = {driver: 3 * nturns, relay: 2 * nturns, 1: int(science)}
    bank = A["reserve"](base, reserved)
    zero = bank.credit + bank.debit
    A["advance_reserved"](bank, {driver: 3 * nturns}, limit=0)
    turns = []
    pilot = 0
    release = None

    def retire(v):
        assert v != sink and bank.stock[v] > 0
        bank.stock[v] -= 1
        bank.stock[sink] += 1

    for step in range(4 * nturns + 2):
        before = bank.credit + bank.debit
        prior = int(bank.debit[driver])
        bank.advance(limit=1, reverse=rev)
        after = int(bank.debit[driver])
        if after == prior:
            continue
        emitted = bank.words(driver)[-(after - prior) :]
        assert after - prior == 3 and all(b < 3 for b in emitted)
        launches = [posts(driver)[int(b)] for b in emitted]
        assert set(launches) == set(posts(driver)) and launches.count(relay) == 1
        for v in launches:
            if v != relay:
                retire(v)
        cut = bank.credit + bank.debit
        arrivals = bank.words(relay)[before[relay] : cut[relay]]
        assert any(
            w >= 3 and bank.a.priority[relay, int(w) - 3] == driver for w in arrivals
        )
        previous_stock = bank.stock.copy()
        previous_hand = int(bank.hand[relay])
        funded = 2 if full else 0
        if funded:
            A["advance_reserved"](bank, {relay: funded}, limit=0)
        n = 3 if full else 1
        repaid = []
        for _ in range(n):
            assert pay(bank, relay)
            v = posts(relay)[int(bank.words(relay)[-1])]
            retire(v)
            repaid.append(v)
        previous_stock[relay] -= 1
        previous_stock[sink] += n
        assert np.array_equal(bank.stock, previous_stock)
        assert bank.hand[relay] == (previous_hand + n) % 3
        if full:
            assert set(repaid) == set(posts(relay))
        turns.append(
            [
                prior - int(base.debit[driver]),
                int(bank.debit[relay]) - int(base.debit[relay]) - n,
                repaid,
            ]
        )
        pilot += repaid.count(1)
        if pilot == launch and release is None:
            release = [
                pilot,
                int(bank.debit[1] + bank.credit[1] - zero[1]),
                int(bank.credit[1] - base.credit[1]),
            ]
            if science:
                A["advance_reserved"](bank, {1: 1}, limit=0)
        if len(turns) == nturns:
            break
    assert len(turns) == nturns
    return dict(
        driver=driver,
        relay=relay,
        launch=launch,
        science=science,
        full=full,
        release=release,
        turns=turns,
        books=E["words"](bank, zero),
        opening={
            str(u): [int(base.credit[u]), int(base.debit[u])]
            for u in (driver, relay, 1)
        },
    )


def acquire(extended):
    base = opening()
    data = {}
    modes = (
        [(4, 2, science, False, "extended") for science in (0, 1)]
        if extended
        else [
            (relay, launch, science, True, "full")
            for relay in (4, 6)
            for launch in (2, 3)
            for science in (0, 1)
        ]
    )
    if not extended:
        modes.extend((4, 2, science, False, "short") for science in (0, 1))
    for relay, launch, science, full, label in modes:
        key = f"{relay}/{launch}/{science}/{label}"
        row = trial(base, relay, launch, science, False, full, extended)
        assert row == trial(base, relay, launch, science, True, full, extended)
        data[key] = row
    roster = {
        u: [base.a.near[int(u)].tolist(), base.a.priority[int(u)].tolist()]
        for row in data.values()
        for u in row["books"]
    }
    return dict(cases=data, roster=roster, sink=int(base.a.sink))


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in (
        [],
        ["--record"],
        ["--extended"],
        ["--extended", "--record"],
    ):
        raise SystemExit("Enable assertions.")
    extra = "--extended" in sys.argv
    raw = json.dumps(acquire(extra), sort_keys=True, separators=(",", ":")).encode()
    file = HERE / ("extended.json.gz" if extra else "books.json.gz")
    if "--record" in sys.argv:
        with file.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(file.read_bytes()) == raw
    print(
        "All pilot and science preparations repeat under opposite service enumeration."
    )
