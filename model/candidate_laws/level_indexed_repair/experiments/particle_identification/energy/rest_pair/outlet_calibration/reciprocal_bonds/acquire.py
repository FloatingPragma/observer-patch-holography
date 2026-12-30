"""Buy the four reciprocal calibration drives and the held allocations."""

import argparse
from collections import Counter
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parent / "acquire.py"))
READ = run_path(str(HERE / "read.py"))
CREW, A, B, BONDS = (READ[k] for k in ("CREW", "A", "B", "BONDS"))


def panel(width, priority, reverse):
    base, ids = LAB["REST"]["opening"](width, priority, "normal", True)
    bank, inbound = LAB["restored"](base, ids, "flight", "")
    assert not inbound
    fill = [u for u in CREW if bank.b.stock[ids[u]] == 0]
    for u in fill:
        bank.funds(u, 1)
    for u in CREW:
        bank.funds(u, 3)
    warm = LAB["settle"](bank, reverse)
    start = LAB["survey"](bank)
    boundary = Counter({u: sum(v not in CREW for v in LAB["P"].chart(u)) for u in CREW})

    def shot(load):
        fork = LAB["copy"](bank.b, ids)
        admissions = []
        for u in sorted(load):
            if load[u]:
                cut = int(fork.b.credit[ids[u]] + fork.b.debit[ids[u]])
                admissions.append([u, cut, load[u]])
                fork.funds(u, load[u])
        paid = LAB["settle"](fork, reverse)
        return dict(admissions=admissions, paid=paid, final=LAB["survey"](fork))

    drives = {u: shot({u: 4032}) for bond in BONDS for u in bond}
    arms = {"blank": shot({}), "boundary": shot(boundary), "all_at_B": shot({B: 15})}
    for n in (3, 0, 5, 1, 4, 2):
        split = Counter({A: n, B: 5 - n})
        arms[f"split/{n}"] = shot(split)
        arms[f"shift/{n}"] = shot(split + boundary)
    return dict(fill=fill, warm=warm, start=start, drives=drives, arms=arms)


def acquire():
    panels = {}
    for priority in (False, True):
        for reverse in (False, True):
            row = panel(3, priority, reverse)
            assert row == panel(5, priority, reverse)
            panels[f"{int(priority)}/{int(reverse)}"] = row
    return json.dumps(panels, sort_keys=True, separators=(",", ":")).encode()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("Enable assertions.")
    data = acquire()
    path = HERE / "books.json.gz"
    if args.record:
        with path.open("xb") as f:
            f.write(gzip.compress(data, mtime=0))
    assert gzip.decompress(path.read_bytes()) == data
    print(
        "Four drives and fifteen source comparisons matched at both widths, priorities and service orders."
    )
