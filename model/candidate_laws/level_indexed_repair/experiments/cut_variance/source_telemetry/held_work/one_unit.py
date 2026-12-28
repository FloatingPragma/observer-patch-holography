"""Take home 11's next paid door, then fund one issue at a time until 22 receives one."""

import argparse
from array import array
from dataclasses import replace
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
CUT = HERE.parents[1]
MASKS = (0, 4, 8, 12)
sys.path.insert(0, str(CUT.parent / "source_cone_geometry/pulse_diamond"))
from read import after_source, book, incidence, load  # noqa: E402


def original(seed):
    parent = CUT / "nested_sources" if seed == 1501 else CUT
    return load(parent / f"books-202-{seed}.json.gz")


def measure():
    import numpy as np

    sys.path.insert(0, str(HERE))
    from measure import Settlement, advance_reserved, checkpoint, grants, pay, prepare, reserve, since

    runs = {}
    for seed in (1499, 1500, 1501):
        archive = original(seed)
        opening = prepare(202, seed=seed, stock=4, reverse_priority=True)
        cold = Settlement(replace(opening, mask=np.zeros_like(opening.mask))).advance()
        for setting in ("cold", *MASKS):
            bank = cold
            if setting != "cold":
                donors = grants(setting, archive["sourcePairs"], "location")
                bank = reserve(cold, donors)
                advance_reserved(bank, donors)
                old = book(archive["modes"]["location"]["runs"][str(setting)]["words"])
                assert book(since(bank, checkpoint(cold))) == {
                    h: bytes(w & 7 for w in row) for h, row in old.items()
                }
            assert bank.settled and (bank.stock[bank.a.active] == 1).all()
            bank = reserve(bank, {11: 3})
            steps = []
            for _ in range(3):
                cut = checkpoint(bank)
                advance_reserved(bank, [11], limit=0)
                pay(bank, array("i", [11]))
                steps.append(since(bank, cut))
                if int(bank.words(11)[-1]) & 7 == 0:
                    break
            runs[f"{seed}/{setting}"] = steps
    return runs


def read(runs):
    assert set(runs) == {f"{s}/{m}" for s in (1499, 1500, 1501) for m in ("cold", *MASKS)}
    readings = {}
    for seed in (1499, 1500, 1501):
        arch = original(seed)
        sites = {int(h): v for h, v in arch["sites"].items()}
        for setting in ("cold", *MASKS):
            key = f"{seed}/{setting}"
            state = sites
            if setting != "cold":
                words = book(arch["modes"]["location"]["runs"][str(setting)]["words"])
                state = after_source(sites, words)
            hand, doors = state[11]["hand"], state[11]["near"]
            forecast = [doors[(hand + j) % 3] for j in range(1 + (-hand) % 3)]
            actual = []
            tickets = []
            for step in runs[key]:
                words = book(step)
                records, _, _, issues, receipts, _, _ = incidence(state, words)
                assert len(records) == 2 and len(issues) == 1 and receipts.keys() == issues.keys()
                ((ticket, idx),) = issues.items()
                assert ticket[0] == 11
                sender, payee = records[idx], records[receipts[ticket]]
                actual.append(payee[0])
                tickets.append([list(ticket), list(sender[1:3]), payee[0], list(payee[1:3])])
                state = after_source(state, words)
            assert actual == forecast and actual[-1] == 22 and 22 not in actual[:-1]
            readings[key] = dict(nextPayee=actual[0], unitsTo22=len(actual), tickets=tickets)
    assert [readings[f"1499/{m}"]["nextPayee"] for m in MASKS] == [22, 22, 24, 22]
    assert [readings[f"1499/{m}"]["unitsTo22"] for m in MASKS] == [1, 1, 3, 1]
    return readings


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    cli.add_argument("--read-only", action="store_true")
    args = cli.parse_args()
    if not __debug__ or args.record and args.read_only:
        cli.error("enable assertions and select independent verification or acquisition")
    path = HERE / "one_unit.json"
    runs = json.loads(path.read_text())["books"] if args.read_only else measure()
    doc = dict(books=runs, readings=read(runs))
    raw = json.dumps(doc, sort_keys=True, indent=2) + "\n"
    if args.record:
        path.write_text(raw)
    assert raw == path.read_text()
