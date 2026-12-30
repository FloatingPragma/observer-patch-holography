"""Continue the original source preparations through six held free releases."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parents[1]
N = run_path(str(SOURCE / "acquire.py"))
R = run_path(str(SOURCE / "read.py"))


def load(p):
    return json.loads(gzip.decompress(p.read_bytes()))


def capture(level):
    row = load(SOURCE / "late.json.gz")[str(level)]
    amounts = load(HERE.parent / "amounts.json.gz")[str(level)]
    control = load(HERE.parent / "controls.json.gz")[str(level)]
    base = N["Settlement"](N["prepare"](level)).advance()
    homes = set(map(int, row["chart"]))
    chart = {int(h): data for h, data in row["chart"].items()}
    for h in homes:
        assert chart[h] == [base.near[h].tolist(), base.priority[h].tolist()]
        assert row["opening"][str(h)] == [int(base.debit[h]), int(base.credit[h])]

    def add(old, home, n=1):
        run = N["reserve"](old, {home: n})
        N["advance_reserved"](run, {home: n})
        assert run.settled
        words = {
            str(h): run.words(h)[int(old.credit[h] + old.debit[h]) :].tobytes().hex()
            for h in homes
            if run.credit[h] != old.credit[h] or run.debit[h] != old.debit[h]
        }
        return run, words

    a, d = row["source"], row["target"]
    depth = R["distances"](chart, [d])
    callers = set(row["standardSources"][:2])
    launchers = []
    for k in (2, 4, 6):
        shell = [h for h in homes - callers if depth[h] == k]
        launchers.extend((min(shell), max(shell)))

    def panel(opening, caller, count, source_words):
        blank = N["reserve"](opening, [a])
        blank.stock[d] -= 1
        blank.stock[base.a.sink] += 1
        bank, fresh = add(blank, caller, count)
        assert fresh == source_words
        return {
            str(q): dict(startCredit=int(bank.credit[q]), words=add(bank, q)[1])
            for q in launchers
        }

    records = {}
    for b in amounts["trials"]:
        caller, n = b["caller"], b["count"]
        records[f"{caller}/{n}"] = panel(base, caller, n, b["clearance"])
    extra = {}
    if level == 1:
        b = control["runs"]["56"]
        opening, paid = add(base, 56)
        assert paid == b["prelude"]
        extra = panel(opening, a, 1, b["flight"])
    return dict(launchers=launchers, records=records, control=extra)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions.")
    data = {level: capture(level) for level in (1, 2)}
    raw = json.dumps(data, separators=(",", ":"), sort_keys=True).encode()
    out = HERE / "books.json.gz"
    if sys.argv[1:]:
        with out.open("xb") as file:
            file.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(out.read_bytes()) == raw
