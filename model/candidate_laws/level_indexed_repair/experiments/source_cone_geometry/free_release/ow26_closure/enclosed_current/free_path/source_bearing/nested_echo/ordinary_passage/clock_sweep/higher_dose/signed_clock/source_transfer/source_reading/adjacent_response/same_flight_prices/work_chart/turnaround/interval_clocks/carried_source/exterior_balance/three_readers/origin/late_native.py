"""Read the first ordinary arrival at 248 with and without the rest balance."""

from pathlib import Path
from runpy import run_path
import gzip
import json
import sys


def acquire(folder, sensor):
    n = run_path(str(folder.parent / "acquire.py"))
    trials = {}

    def probe(base, rev):
        rows = []
        for _ in range(4):
            b = n["reserve"](base, {162: 1})
            begin = b.credit + b.debit
            grant = n["admit"](b, 162, 1)
            readings = []
            while not b.settled:
                before = int(b.credit[248])
                b.advance(limit=1, reverse=rev)
                if b.credit[248] != before:
                    readings.append(
                        [before + 1, *map(int, b.known[248]), int(b.mask[248])]
                    )
            rows.append(
                dict(purchase=grant, books=n["words"](b, begin), readings=readings)
            )
            base = b
        return rows

    def follow(bank, label, arm, rev):
        if (label, arm) != ("at25", "parked"):
            return
        assert bank.a.bea == 207
        row = {}
        for buyer in (23, 10, 25):
            unit = n["reserve"](bank, {buyer: 1})
            begin = unit.credit + unit.debit
            admission = n["admit"](unit, buyer, 1)
            while not unit.credit[207]:
                assert not unit.settled
                unit.advance(limit=1, reverse=rev)
                if sensor and unit.credit[10] == 92:
                    unit.mask[10] |= 1
            prefix = n["words"](unit, begin)
            data = {}
            for name in ("original", "parked", "replaced"):
                b = n["reserve"](unit, {207: 2})
                parked = n["park"](b, 207) if name != "original" else None
                restored = n["admit"](b, 207, 1) if name == "replaced" else None
                b.advance(reverse=rev)
                assert n["words"](b, begin) == prefix
                direct = probe(b, rev)
                measured = []

                def after(test, where, branch, reverse):
                    assert (where, branch, reverse) == ("rest", name, rev)
                    measured.extend(probe(test, rev))

                balance = n["measure"](unit, "rest", name, rev, follow=after)
                for a, m in zip(direct, measured, strict=True):
                    assert a["books"] == m["books"]
                data[name] = dict(
                    parked=parked,
                    restored=restored,
                    direct=direct,
                    balance=balance,
                    measured=measured,
                )
                print(
                    buyer,
                    name,
                    rev,
                    [r["readings"] for r in direct if r["readings"]],
                    [r["readings"] for r in measured if r["readings"]],
                )
            row[str(buyer)] = dict(admission=admission, prefix=prefix, data=data)
        assert trials.setdefault("starts", row) == row

    old = json.loads(gzip.decompress((folder.parent / "books.json.gz").read_bytes()))
    assert n["collect"](reporter=207, follow=follow) == old
    return trials["starts"]


def collect(folder):
    rows = {
        k: acquire(folder, sensor) for k, sensor in (("plain", False), ("marked", True))
    }
    return json.dumps(rows, sort_keys=True, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates the evidence once.")
    here = Path(__file__).resolve().parent
    raw = collect(here.parent)
    path = here / "late.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
