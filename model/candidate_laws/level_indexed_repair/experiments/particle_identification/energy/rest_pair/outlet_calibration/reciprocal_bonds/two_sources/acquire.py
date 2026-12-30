"""Drive two further bond meters and purchase the registered pair comparisons."""

import gzip
import json
import sys
from itertools import combinations
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parents[1] / "acquire.py"))
CREW = LAB["CREW"]
A, B = LAB["A"], LAB["B"]
METERS = ((32676864, 32676871), (32674330, 32674335))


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

    drives = {u: shot({u: 4032}) for bond in METERS for u in bond}
    sites = sorted(CREW)
    pairs = [
        shot({sites[i]: 1 + (i + 2 * j) % 5, sites[j]: 1 + (3 * i + j) % 7})
        for i, j in combinations(range(len(sites)), 2)
    ]
    controls = {
        "four_left": {1: 3, 10: 1},
        "four_right": {0: 1, 7: 3},
        "five_left": {2: 1, 6: 4},
        "five_right": {4: 4, 5: 1},
        "centre": {10: 3},
        "shell": {7: 1, 8: 1, 9: 1},
        "AB": {5: 1, 12: 1},
        "AB_plus_neighbour": {5: 1, 12: 1, 6: 1},
    }
    return dict(
        warm=warm,
        start=start,
        drives=drives,
        pairs=pairs,
        controls={
            k: shot({sites[i]: n for i, n in load.items()})
            for k, load in controls.items()
        },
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
        "Four reciprocal drives, 78 held pairs and eight controls reproduced at both collars, both priorities and both service orders."
    )


if __name__ == "__main__":
    main()
