"""Passive registration from the opening. Read the local counters on each receipt."""
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
N = run_path(str(HERE.parent/"acquire.py"))
READERS = (14, 31, 46)


def menu(near, depth):
    homes = {7, 52}
    for _ in range(depth):
        homes |= {int(v) for h in homes for v in near[h]}
    return sorted(homes)


def probe(bank, buyer, reverse):
    test = N["reserve"](bank, {buyer: 1})
    start = test.credit + test.debit
    ticket = N["admit"](test, buyer, 1)
    readings = {str(h): [] for h in READERS}
    while not test.settled:
        before = [int(test.credit[h]) for h in READERS]
        test.advance(limit=1, reverse=reverse)
        for h, n in zip(READERS, before):
            if test.credit[h] != n:
                assert test.credit[h] == n+1
                readings[str(h)].append([n+1, *map(int, test.known[h])])
    return dict(purchase=ticket, books=N["words"](test, start), readings=readings)


def collect(depth):
    old = json.loads(gzip.decompress((HERE.parent/"books.json.gz").read_bytes()))
    past = json.loads(gzip.decompress((HERE/"past.json.gz").read_bytes()))
    data, roster = {}, {}

    def follow(bank, label, arm, reverse):
        assert bank.a.bea == 25
        if label != "at25":
            return
        assert past[f"{label}/{arm}"] == {
            str(int(u)): [bank.near[u].tolist(), bank.priority[u].tolist(),
                          bank.words(u).tobytes().hex()]
            for u in N["np"].flatnonzero(bank.credit + bank.debit)
        }
        trials = {}
        def contact(h):
            roster[str(h)] = [bank.near[h].tolist(), bank.priority[h].tolist()]
        for buyer in menu(bank.near, depth):
            contact(buyer)
            trials[str(buyer)] = case = probe(bank, buyer, reverse)
            for h in case["books"]:
                contact(int(h))
            if buyer in (7, 52):
                saved = old["cuts"][label][arm]["probes"][str(buyer)]
                assert saved == {k: case[k] for k in ("purchase", "books")}
        if reverse:
            assert data[arm] == trials
        else:
            data[arm] = trials

    assert N["collect"](reporter=25, follow=follow) == old
    assert set(data) == {"original", "parked", "replaced"}
    return json.dumps(dict(trials=data, roster=roster), sort_keys=True, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record writes evidence once.")
    raw = collect(3)
    earlier = json.loads(gzip.decompress((HERE/"transfer.json.gz").read_bytes()))
    full = json.loads(raw)
    for key, arms in earlier["trials"].items():
        for u, item in arms.items():
            assert full["trials"][key][u] == item
    for u, doors in earlier["roster"].items():
        assert full["roster"][u] == doors
    path = HERE/"third.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("The registration preserves the archive. Both orders agree on every extended release.")
