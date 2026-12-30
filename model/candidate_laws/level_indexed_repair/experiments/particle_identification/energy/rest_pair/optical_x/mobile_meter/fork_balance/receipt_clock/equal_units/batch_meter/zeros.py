"""Challenge the fixed eight-source detector with three independently paid outlet arrivals."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE / "acquire.py"))
T, W, P = (A[key] for key in ("T", "W", "P"))


def arrive(cut, source, target):
    lab = cut.copy()
    lab.park(P)
    preparation = []
    lab.face(source, target, preparation)
    if lab.b.stock[lab.ids[target]] == 0:
        lab.funds(target, 1)
        preparation.append(["fill", target])
    assert lab.b.stock[lab.ids[target]] == 1
    old = lab.b.debit + lab.b.credit
    lab.funds(source, 1)
    lab.command([lab.ids[source]])
    ticket = lab.ticket(source)
    assert ticket[1] == target and lab.b.stock[lab.ids[target]] == 2
    return dict(
        preparation=preparation,
        ticket=ticket,
        payment=lab.pages(old),
        parked=A["survey"](lab, target, ()),
        redeemed=A["survey"](lab, target, (), True),
    )


def campaign(width, sense):
    tickets, cuts = A["CLOCK"]["flight"](width, sense)
    rows = {
        str(target): arrive(cuts[P], source, target)
        for source, target in ((T, 33363974), (W, 32670726), (W, 32676864))
    }
    return dict(tickets=tickets, rows=rows)


if __name__ == "__main__":
    if sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("usage: python -IB zeros.py [--record]")
    archive = {}
    for width, sense in ((5, 1), (6, -1)):
        archive[f"{width}/{sense}"] = campaign(width, sense)
        print(width, sense, flush=True)
    raw = json.dumps(archive, sort_keys=True, separators=(",", ":")).encode()
    target = HERE / "outlets.json.gz"
    if sys.argv[1:] and not target.exists():
        target.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(target.read_bytes()) == raw
