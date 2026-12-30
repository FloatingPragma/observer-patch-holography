"""Price the four-home reference at the receipt which precedes a free signal's turn."""
from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
E = run_path(str(HERE.parent / "acquire.py"))
DESIGN = run_path(str(HERE / "forecast.py"))
A, F = E["A"], E["F"]
load = F["BASE"]["load_file"]
BIDS, JUNCTIONS = DESIGN["BIDS"], DESIGN["JUNCTIONS"]


def suffix(bank, versions):
    end = bank.credit + bank.debit
    return {str(u): bank.words(int(u))[versions[u]:].tobytes().hex()
            for u in np.flatnonzero(end != versions)}


def measure(source, buyer, old_flight, reverse, extra_sites=None, bids=BIDS):
    cut, receiver, back, side = JUNCTIONS[buyer]
    start = source.credit + source.debit
    flight = A["reserve"](source, {buyer:1})
    A["advance_reserved"](flight, {buyer:1}, limit=0, reverse=reverse)
    assert flight.funding_log[buyer,int(start[buyer])][-1] == 1
    while int((flight.credit-source.credit).sum()) < cut:
        assert not flight.settled
        flight.advance(limit=1, reverse=reverse)
    assert int((flight.credit-source.credit).sum()) == cut
    assert flight.credit[receiver] == source.credit[receiver]+1
    prefix = suffix(flight, start)
    assert prefix[str(receiver)] == bytes([3+source.priority[receiver].tolist().index(back)]).hex()
    versions = flight.credit + flight.debit
    control = A["reserve"](flight, {})
    control.advance(reverse=reverse)
    assert control.settled and suffix(control, start) == old_flight
    blank = suffix(control, versions)
    arms = {}
    sites = sorted((5,receiver,back,side)) if extra_sites is None else extra_sites
    for n in bids:
        sales = {}
        for u in sites:
            bank = A["reserve"](flight, {u:n})
            A["advance_reserved"](bank, {u:n}, reverse=reverse)
            version = int(versions[u])
            assert bank.settled and bank.funding_log[u,version][-1] == n
            sales[str(u)] = dict(grant=[u,version,n], books=suffix(bank,versions))
        arms[str(n)] = sales
    return dict(prefix=prefix,blank=blank,bids=arms)


def acquire(extra_sites=None, bids=BIDS):
    prices = json.loads((HERE/"forecast.json").read_text())
    earlier = load(HERE.parent.parent/"books.json.gz")
    exterior = load(HERE.parent/"books.json.gz")
    panel = F["calibration"]()[0]["panels"]["97"]
    old = load(F["HERE"]/"books.json.gz")["books"]["97"]["flights"]["0"]
    mesh = A["prepare"](202,seed=1477)
    residents = np.zeros_like(mesh.stock)
    residents[list(A["layers"](mesh))] = 1
    quiet = A["Settlement"](replace(mesh,stock=residents,mask=np.zeros_like(mesh.mask))).advance()
    for reverse in (False, True):
        sourced, book = E["shot"](quiet,5,97,reverse=reverse)
        assert book == panel["source"]
        grown = E["weak"](sourced,panel["trials"][F["WEAK"]],reverse)
        opening, book = E["shot"](grown,0,1,reverse=reverse)
        assert book == old
        panels, seen = {}, set()
        for case in DESIGN["CASES"]:
            fund = {u:n for u,n in zip((5,12,25,35,27),case) if n}
            admission = {str(k):v for k,v in fund.items()}
            if case == DESIGN["FLIGHTS"]["EQUIVALENT"]:
                key, science = "replacement-at-27", exterior["replacement"]
            else:
                key, = [key for key,row in earlier["cases"].items() if row["funding"] == admission]
                science = earlier["cases"][key]["science"]
            source, paid, grants = E["spend"](opening,fund,reverse)
            assert paid == science and grants == admission
            group = {}
            for buyer in JUNCTIONS:
                answer = measure(source,buyer,exterior["flights"][key][str(buyer)],reverse,extra_sites,bids)
                for tape in (answer["prefix"],answer["blank"]):
                    seen.update(tape)
                for row in answer["bids"].values():
                    for sale in row.values():
                        seen.update(sale["books"])
                group[str(buyer)] = answer
            panels[DESIGN["FLIGHTS"]["label"](case)] = group
        assert panels.keys() == prices.keys()
        result = dict(panels=panels,roster={u:[mesh.near[int(u)].tolist(),mesh.priority[int(u)].tolist()]
                                           for u in sorted(seen)})
        if reverse:
            assert baseline == result
        else:
            baseline = result
    return baseline


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates the signed archive.")
    output = json.dumps(acquire(),sort_keys=True,separators=(",",":")).encode()
    file = HERE / "books.json.gz"
    if sys.argv[1:]:
        with file.open("xb") as f:
            f.write(gzip.compress(output,mtime=0))
    assert gzip.decompress(file.read_bytes()) == output
    print("Reproduced 72 funded bids at six recorded incoming receipts in both service orders.")
