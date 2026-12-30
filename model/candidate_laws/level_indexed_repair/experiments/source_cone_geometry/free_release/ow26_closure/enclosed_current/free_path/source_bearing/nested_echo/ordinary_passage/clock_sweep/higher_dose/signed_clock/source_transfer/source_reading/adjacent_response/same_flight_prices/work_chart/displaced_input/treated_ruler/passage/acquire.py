"""Intervene on an ongoing free release immediately after specified signed receipts."""
from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
T = run_path(str(HERE.parent/"acquire.py"))
A, shot, weak, spend = (T[k] for k in ("A", "shot", "weak", "spend"))
BASE = T["source_lab"]["F"]["BASE"]


def suffix(bank, before):
    return {str(u): bank.words(int(u))[before[u]:].tobytes().hex()
            for u in np.flatnonzero(bank.credit + bank.debit != before)}


def measure(treated, route, old_flight, reverse, seen):
    # Admit only the unsteered unit. Pending ranging grants are independent forks.
    flight = A["reserve"](treated, {18: 1})
    start = treated.credit + treated.debit
    A["advance_reserved"](flight, {18: 1}, limit=0, reverse=reverse)
    assert flight.funding_log[18, int(start[18])][-1] == 1
    cuts = {}
    for j in (0, 1, 2, "final"):
        if j == "final":
            flight.advance(reverse=reverse)
            assert flight.settled
        elif j:
            target = route[j]
            before_receipts = flight.credit.copy()
            while flight.credit[target] == before_receipts[target]:
                assert not flight.settled
                flight.advance(limit=1, reverse=reverse)
            assert int(np.sum(flight.credit - before_receipts)) == int(flight.credit[target]-before_receipts[target]) == 1
        versions = flight.credit + flight.debit
        prefix = suffix(flight, start)
        if j == "final":
            assert prefix == old_flight
        else:
            assert sum(len(bytes.fromhex(w)) for w in prefix.values()) == 2*j
            assert sum((flight.credit-treated.credit).tolist()) == j
        seen.update(prefix)
        # The blank must preserve the live prefix and give the unchanged natural flight.
        blank = A["reserve"](flight, {})
        blank.advance(reverse=reverse)
        assert blank.settled and suffix(blank, start) == old_flight
        remainder = suffix(blank, versions)
        bids, entries = {}, {}
        for n in (6, 12, 24):
            group, purchased = {}, {}
            for u in sorted({5, *route}):
                end = A["reserve"](flight, {u:n})
                A["advance_reserved"](end, {u:n}, reverse=reverse)
                assert end.settled and not end.remaining and end.funding_log[u,int(versions[u])][-1] == n
                word = suffix(end, versions)
                for v,tape in prefix.items():
                    assert end.words(int(v))[start[int(v)]:versions[int(v)]].tobytes().hex() == tape
                group[str(u)] = word
                purchased[str(u)] = [u, int(versions[u]), n]
                seen.update(word)
            bids[str(n)], entries[str(n)] = group, purchased
        cuts[str(j)] = {"prefix":prefix, "blank":remainder, "bids":bids, "funding":entries}
    return cuts


def acquire():
    f = T["source_lab"]["F"]
    panel = f["calibration"]()[0]["panels"]["97"]
    opening = BASE["load_file"](T["LAB"]["METER"].parents[1]/"books.json.gz")["books"]["97"]["flights"]["0"]
    prior = BASE["load_file"](HERE.parent/"books.json.gz")["arms"]
    mesh = A["prepare"](202, seed=1477)
    residents = np.zeros_like(mesh.stock)
    residents[list(A["layers"](mesh))] = 1
    quiet = A["Settlement"](replace(mesh, stock=residents, mask=np.zeros_like(mesh.mask))).advance()
    repeat = None
    for reverse in (False, True):
        sourced, word = shot(quiet, 5, 97, reverse=reverse)
        assert word == panel["source"]
        weak_bank = weak(sourced, panel["trials"][f["WEAK"]], reverse)
        before, word = shot(weak_bank, 0, 1, reverse=reverse)
        assert word == opening
        arms, seen = {}, set()
        for label, grants, route in (("away", {9:3,35:3}, [18,35,18]),
                                    ("toward", {7:4,9:1,35:1}, [18,7,0])):
            treated, purchase, entry = spend(before, grants, reverse)
            assert purchase == prior[label]["treatment"] and entry == {str(k):v for k,v in grants.items()}
            seen.update(purchase)
            cuts = measure(treated, route, prior[label]["grant_at_18"], reverse, seen)
            arms[label] = {"treatment":purchase, "flight":cuts["final"]["prefix"], "cuts":cuts}
        data = {"arms":arms, "enrolled":{v:[mesh.near[int(v)].tolist(), mesh.priority[int(v)].tolist()] for v in seen}}
        if reverse:
            assert repeat == data
        else:
            repeat = data
    return repeat


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates new evidence.")
    assert (HERE/"forecast.json").is_file()
    data = acquire()
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    file = HERE/"books.json.gz"
    if sys.argv[1:]:
        with file.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(file.read_bytes()) == raw
    print("Reproduced both arms, four recorded cuts and 84 bid continuations in both service orders.")
