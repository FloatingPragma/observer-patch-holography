"""Ask two receipt clocks and the two-face instrument on matched copies."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE / "acquire.py"))
C = run_path(str(HERE / "clocks.py"))
SITES = set(C["EDGES"]).union(*C["EDGES"].values())


def clock(parent, donor, count, period):
    lab = A["instrument"](parent, SITES)
    workers = C["CIRCUITS"][period]
    ids, b = lab.ids, lab.b
    pilot = C["K"]
    start = lab.price_state(C["EDGES"])
    if count:
        lab.funds(donor, count - 1)
    else:
        lab.park(donor)
    for u in (*workers, pilot):
        lab.funds(u, 1)
    assert b.stock[ids[pilot]] == 1

    def clear():
        while any(b.stock[ids[w]] > 1 for w in workers):
            for w in workers:
                i = ids[w]
                lab.command([i] * (int(b.stock[i]) - 1))

    old = b.credit + b.debit
    clear()
    warm = lab.pages(old)
    old = b.credit + b.debit
    for _ in range(21 + 2 * period):
        lab.funds(C["T"], 1)
        clear()
        lab.funds(pilot, 3)
        lab.command([ids[pilot]] * 3)
    return [start, warm, lab.pages(old)]


def expose(lab, stop, menu):
    if stop not in (8, 9):
        return {}
    donor = C["P"] if stop == 8 else C["Y"]
    return {
        str(n): [A["assay"](lab, "batch", donor, n - 1),
                 *(clock(lab, donor, n, period) for period in C["CIRCUITS"])]
        for n in menu[donor]
    }


if __name__ == "__main__":
    assert __debug__ and sys.argv[1:] in ([], ["--record"])
    for filename, menu in (("clocks", C["BATCH"]), ("combined", C["HELD"])):
        records = {}
        for w in (5, 6, 7):
            for s in (-1, 1):
                print(filename, w, s, flush=True)
                records[f"{s}/{w}"] = A["campaign"](
                    w, s, lambda lab, n: expose(lab, n, menu)
                )
        raw = json.dumps(records, sort_keys=True, separators=(",", ":")).encode()
        file = HERE / f"{filename}.json.gz"
        if sys.argv[1:] and not file.exists():
            with file.open("xb") as f:
                f.write(gzip.compress(raw, mtime=0))
        assert gzip.decompress(file.read_bytes()) == raw
