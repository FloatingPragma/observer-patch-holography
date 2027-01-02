"""A purchase after parking, a one-bit clock report, a second balance and fresh probes."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys


def collect(folder):
    n = run_path(str(folder.parent / "acquire.py"))
    old = json.loads(gzip.decompress((folder.parent / "books.json.gz").read_bytes()))
    past = json.loads(gzip.decompress((folder / "past.json.gz").read_bytes()))
    census = json.loads(gzip.decompress((folder / "census.json.gz").read_bytes()))
    records = {}

    def probes(b, reverse):
        result = {}
        for h in sorted(map(int, census["trials"]["parked"])):
            test = n["reserve"](b, {h: 1})
            before = test.credit + test.debit
            ticket = n["admit"](test, h, 1)
            test.advance(reverse=reverse)
            assert test.settled
            result[str(h)] = dict(purchase=ticket, books=n["words"](test, before))
        return result

    def release(base, buyer, reverse, sensor):
        unit = n["reserve"](base, {buyer: 1})
        start = unit.credit + unit.debit
        purchase = n["admit"](unit, buyer, 1)
        assert not unit.mask.any() and unit.credit[38] == 38 and unit.credit[10] == 91
        observed = []
        while not unit.credit[207]:
            assert not unit.settled
            before = int(unit.credit[38])
            unit.advance(limit=1, reverse=reverse)
            if sensor and unit.credit[10] == 92:
                unit.mask[10] |= 1
            if before == 38 and unit.credit[38] == 39:
                observed.append([39, *map(int, unit.known[38]), int(unit.mask[38])])
        (first,) = observed
        source = n["words"](unit, start)
        if not sensor:
            unit.advance(reverse=reverse)
            return source, probes(unit, reverse)

        later = {}

        def after(b, label, arm, rev):
            assert (label, arm, rev) == ("rest", "original", reverse)
            later.update(probes(b, rev))

        balance = n["measure"](unit, "rest", "original", reverse, follow=after)
        assert balance.pop("probes") == {h: later[h] for h in ("7", "52")}
        return dict(
            purchase=purchase, source=source, first=first, balance=balance, later=later
        )

    def plain(books):
        return {
            h: bytes(x & 7 for x in bytes.fromhex(w)).hex() for h, w in books.items()
        }

    def follow(bank, label, arm, reverse):
        if label != "at25" or arm != "parked":
            return
        assert bank.a.bea == 23
        assert past["at25/parked"] == {
            str(int(h)): [
                bank.near[h].tolist(),
                bank.priority[h].tolist(),
                bank.words(h).tobytes().hex(),
            ]
            for h in n["np"].flatnonzero(bank.credit + bank.debit)
        }
        for buyer in (23, 10, 25):
            marked = release(bank, buyer, reverse, True)
            direct, control = release(bank, buyer, reverse, False)
            assert direct == plain(marked["source"])
            assert set(control) == set(marked["later"])
            for h, probe in control.items():
                assert probe["books"] == plain(marked["later"][h]["books"])
            assert records.setdefault(str(buyer), marked) == marked
            print("Buyer", buyer, "reverse", reverse, "reading", marked["first"])

    assert n["collect"](reporter=23, follow=follow) == old
    return json.dumps(records, sort_keys=True, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates the evidence once.")
    here = Path(__file__).resolve().parent
    raw = collect(here.parent)
    path = here / "books.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("Both orders, with and without the detector and final balance, agree.")
