"""Calibrate three outlet readers and purchase held small-source challenges."""

import gzip
import json
import sys
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parents[1] / "acquire.py"))
CREW = LAB["CREW"]
A, B = LAB["A"], LAB["B"]
DOSES = (3, 7, 2, 5, 1, 4, 7, 1, 3, 6, 2, 5, 4)


def panel(width, priority, reverse):
    base, ids = LAB["REST"]["opening"](width, priority, "normal", True)
    lab, inlet = LAB["restored"](base, ids, "flight", "")
    assert not inlet
    for u in CREW:
        if lab.b.stock[ids[u]] == 0:
            lab.funds(u, 1)
    for u in CREW:
        lab.funds(u, 3)
    warm = LAB["settle"](lab, reverse)
    start = LAB["survey"](lab)

    def shot(load):
        fork = LAB["copy"](lab.b, ids)
        orders = []
        for u, grants in sorted(load.items()):
            cut = int(fork.b.credit[ids[u]] + fork.b.debit[ids[u]])
            orders.append([u, cut, grants])
            fork.funds(u, grants)
        paid = LAB["settle"](fork, reverse)
        return dict(admissions=orders, paid=paid, final=LAB["survey"](fork))

    drives = {u: shot({u: 4032}) for u in (32670726, 32676864, 32676866)}
    loads = [{u: n} for u, n in zip(sorted(CREW), DOSES, strict=True)]
    loads.extend([{}, {A: 2}, {32676866: 1, 32676893: 1}, {B: 2}, {B: 1, 32674335: 1}])
    return dict(
        warm=warm, start=start, drives=drives, trials=[shot(load) for load in loads]
    )


def main():
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a new archive.")
    panels = {}
    for priority in (False, True):
        for reverse in (False, True):
            result = panel(3, priority, reverse)
            assert panel(5, priority, reverse) == result
            panels[f"{int(priority)}/{int(reverse)}"] = result
    raw = json.dumps(panels, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as handle:
            handle.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(
        "Three new reciprocal drives and eighteen small-source trials reproduced at both collars, both priorities and both service orders."
    )


if __name__ == "__main__":
    main()
