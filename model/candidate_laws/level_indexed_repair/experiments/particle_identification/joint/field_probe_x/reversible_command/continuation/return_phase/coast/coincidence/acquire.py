"""One uninterrupted Z reserve, with a single change in service permissions."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE.parent / "acquire.py"))
R, LAB = A["R"], A["LAB"]
N, W, P, Z = A["CREW"]
H = A["H"]
ROSTER = A["ROSTER"]


def trial(base, order, first):
    lab = LAB["Lab"](
        LAB["clone"](base.b, base.ids, space=1200, roster=ROSTER), base.ids
    )
    b = lab.b
    assert not b.mask.any() and all(b.stock[lab.ids[u]] == 1 for u in (*order, H))
    before = lab.price_state(ROSTER)
    old = b.credit + b.debit
    pilot, science = [], []
    lab.funds(Z, 144)
    # Consecutive 84-visit stages. Only the science visit frequency changes.
    for spacing in (first, 3 - first):
        for turn in range(1, 84 * spacing + 1):
            lab.funds(H, 3)
            for _ in range(3):
                lab.command([lab.ids[H]])
                ticket = lab.ticket(H)
                pilot.append(ticket)
                lab.park(ticket[1])
            assert sum(t[1] == Z for t in pilot[-3:]) == 1
            if turn % spacing == 0:
                for u in order:
                    if b.stock[lab.ids[u]] > 1:
                        lab.command([lab.ids[u]])
                        science.append(lab.ticket(u))
    assert len(pilot) == 756 and len(science) == 288
    assert all(b.stock[lab.ids[u]] == 1 for u in order)
    return dict(
        before=before,
        after=lab.price_state(ROSTER),
        pages=lab.pages(old),
        pilot=pilot,
        science=science,
    )


def run(width, sense):
    _, (cut,) = R["FORK"]["catch"](width, sense, P, True, stop_numbers=(7,))
    base, setup = R["commissioned"](cut, N)
    archive = json.loads(gzip.decompress((HERE.parent / "books.json.gz").read_bytes()))
    assert setup == archive[str(width)]["setup"]
    return {
        f"{tag}/{first}": trial(base, order, first)
        for tag, order in (("NWPZ", (N, W, P, Z)), ("ZPWN", (Z, P, W, N)))
        for first in (1, 2)
    }


if __name__ == "__main__":
    assert __debug__ and sys.argv[1:] in ([], ["--record"])
    payload = json.dumps(
        {str(w): run(w, s) for w, s in ((5, 1), (6, -1))},
        sort_keys=True,
        separators=(",", ":"),
    ).encode()
    target = HERE / "books.json.gz"
    if sys.argv[1:]:
        with target.open("xb") as stream:
            stream.write(gzip.compress(payload, mtime=0))
    assert payload == gzip.decompress(target.read_bytes())
    print("Verified both pace orders and service orders on both mountings.")
