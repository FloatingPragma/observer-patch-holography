"""Mount separately funded clocks off the predicted path of one free grant."""

from collections import Counter
from dataclasses import replace
import gzip
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parent / "acquire.py"))
A = LAB["A"]
PRE = run_path(str(HERE / "predict.py"))
load = LAB["load"]
TURNS = 100


def trial(start, buyer, clocks, science, reverse):
    drivers = {k for k, _ in clocks.values()}
    assert buyer not in drivers
    if not drivers:
        return LAB["shot"](start, buyer, 1, reverse=reverse)[1] if science else {}
    budgets = {k: 1 + 3*TURNS - int(start.stock[k]) for k in drivers}
    # Leave a spare uncalled grant for the collector-controlled account.
    budget = Counter(budgets)
    budget[buyer] += 2
    bank = A["reserve"](start, budget)
    cut = start.credit+start.debit
    delayed = science and str(buyer) in clocks
    if science and not delayed:
        budgets[buyer] = 1
    A["advance_reserved"](bank, budgets, limit=0)
    while not bank.settled:
        before = bank.debit.copy()
        bank.advance(limit=1, reverse=reverse)
        for k in np.flatnonzero(before != bank.debit):
            if k not in drivers:
                continue
            assert bank.debit[k]-before[k] == 3
            # One full turn. All its deposits are collected on delivery.
            for u in bank.a.near[k]:
                if u != bank.a.sink:
                    assert bank.stock[u] > 0
                    bank.stock[u] -= 1
                    bank.stock[bank.a.sink] += 1
        if delayed and bank.credit[buyer]-start.credit[buyer] == 2:
            assert bank.debit[buyer] == start.debit[buyer]
            A["advance_reserved"](bank, {buyer: 1}, limit=0)
            delayed = False
    assert not delayed
    assert all(bank.debit[k]-start.debit[k] == 3*TURNS for k in drivers)
    assert np.all(bank.stock >= 0) and np.all(bank.stock[:-1] <= 1)
    assert bank.stock.sum() == start.stock.sum()+sum(budgets[k] for k in drivers)+int(science)
    return {str(u): bank.words(u)[cut[u]:].tobytes().hex()
            for u in map(int, np.flatnonzero(bank.credit+bank.debit != cut))}


def capture(record):
    targets = load(HERE / "forecasts.json.gz")
    old = load(HERE.parent.parent / "books.json.gz")
    extra = load(HERE.parent.parent / "projected/neighbours.json.gz")
    training = load(HERE.parent / "training.json.gz")
    result = {}
    for key, cases in targets.items():
        level, seed = map(int, key.split("/"))
        mesh = A["prepare"](level, seed=seed)
        stock = np.zeros_like(mesh.stock)
        stock[list(A["layers"](mesh))] = 1
        bank = A["Settlement"](replace(mesh, stock=stock, mask=np.zeros_like(mesh.mask))).advance()
        for u, (near, priority) in training[key]["roster"].items():
            assert mesh.near[int(u)].tolist() == near and mesh.priority[int(u)].tolist() == priority
        result[key] = {}
        for reverse in (False, True):
            openings = {}
            for case, clocks in cases.items():
                source, dose, buyer = map(int, case.split("/"))
                if (source, dose) not in openings:
                    start, pulse = LAB["shot"](bank, source, dose, reverse=reverse)
                    assert pulse == PRE["LAB"]["source_pages"](old[key], extra[key], source, dose)
                    openings[source, dose] = start
                rows = [trial(openings[source, dose], buyer, clocks, live, reverse)
                        for live in (False, True)]
                if reverse:
                    assert rows == result[key][case]
                else:
                    result[key][case] = rows
        print(key, len(cases), "matched releases with and without the probe", flush=True)
    file = HERE / "books.json.gz"
    if record:
        data = json.dumps(result, sort_keys=True, separators=(",", ":")).encode()
        with file.open("xb") as out:
            out.write(gzip.compress(data, mtime=0))
    assert load(file) == result
    print(sha256(file.read_bytes()).hexdigest())


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record only on first capture.")
    capture(bool(sys.argv[1:]))
