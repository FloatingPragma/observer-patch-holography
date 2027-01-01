"""Repeat each purchase with the same funding and three extra detector bits."""
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
T = run_path(str(HERE/"transfer_native.py"))
N = T["N"]
OUTER = {7: 0, 18: 9, 35: 56, 52: 79}
QUESTION, ENTRY, DATE = 1, 2, 4


def load(name):
    return json.loads(gzip.decompress((HERE/name).read_bytes()))


def observe(bank, buyer, reverse, *, visits=False):
    test = N["reserve"](bank, {buyer: 1})
    start = test.credit + test.debit
    ticket = N["admit"](test, buyer, 1)
    assert not test.mask.any()
    test.mask[buyer] |= QUESTION
    readings = {str(h): [] for h in T["READERS"]}
    payer = buyer
    dated = False
    heard = 0
    while not test.settled:
        dest = int(test.near[payer, test.hand[payer]])
        if payer == 14 and dest == 31 and not dated:
            assert test.mask[14] & QUESTION
            if test.credit[14] == 159:
                test.mask[14] |= DATE
            dated = True
        debit = int(test.debit[payer])
        known = bool(test.mask[dest] & QUESTION)
        test.advance(limit=1, reverse=reverse)
        if debit == test.debit[payer]:
            continue
        assert test.debit[payer] == debit+1
        if dest == test.a.sink:
            test.advance(reverse=reverse)
            break
        assert test.mask[dest] & QUESTION
        if not known and OUTER.get(dest) == payer:
            test.mask[dest] |= ENTRY
        if visits and dest == 137:
            heard += 1
            test.mask[dest] |= 8 if heard == 1 else 16
        if dest in T["READERS"]:
            readings[str(dest)].append([int(test.credit[dest]), *map(int, test.known[dest])])
        payer = dest
    return dict(purchase=ticket, books=N["words"](test, start), readings=readings)


def plain(case):
    return dict(case, books={u: bytes(x & 7 for x in bytes.fromhex(w)).hex()
                             for u, w in case["books"].items()})


def collect():
    old = load("../books.json.gz")
    third = load("third.json.gz")
    past = load("past.json.gz")
    buyers = set.intersection(*(set(past[f"at25/{arm}"]) for arm in third["trials"]))
    trials, roster, extra = {}, {}, {}
    def follow(bank, label, arm, reverse):
        if label != "at25":
            return
        row, enriched = {}, {}
        for u in sorted(buyers, key=int):
            baseline = T["probe"](bank, int(u), reverse)
            marked = observe(bank, int(u), reverse)
            assert plain(marked) == baseline
            if u in third["trials"][arm]:
                assert baseline == third["trials"][arm][u]
            row[u] = marked
            trial = observe(bank, int(u), reverse, visits=True)
            assert trial["readings"] == marked["readings"] and trial["purchase"] == marked["purchase"]
            assert {h: bytes(x & 63 for x in bytes.fromhex(w)).hex()
                    for h, w in trial["books"].items()} == marked["books"]
            enriched[u] = {h: w for h, w in trial["books"].items() if w != marked["books"][h]}
            for key in marked["books"]:
                h = int(key)
                roster[key] = [bank.near[h].tolist(), bank.priority[h].tolist()]
        assert trials.setdefault(arm, row) == row
        assert extra.setdefault(arm, enriched) == enriched
        print(arm, reverse, len(row))
    assert N["collect"](reporter=25, follow=follow) == old
    assert trials["original"] == trials["replaced"]
    return [json.dumps(obj, sort_keys=True, separators=(",", ":")).encode()
            for obj in (dict(trials=trials, roster=roster), extra)]


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record writes evidence once.")
    raw, extra = collect()
    path = HERE/"census.json.gz"
    assert gzip.decompress(path.read_bytes()) == raw
    more = HERE/"visits.json.gz"
    if sys.argv[1:]:
        with more.open("xb") as f:
            f.write(gzip.compress(extra, mtime=0))
    assert gzip.decompress(more.read_bytes()) == extra
    print("Every tested buyer agrees with the plain release and the other service order.")
