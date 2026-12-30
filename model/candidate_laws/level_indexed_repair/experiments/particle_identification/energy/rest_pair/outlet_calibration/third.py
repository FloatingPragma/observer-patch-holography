"""Follow the previously enrolled A diversion and apply the fixed two receiving standards."""

import gzip
import json
import sys
from dataclasses import replace
from pathlib import Path
from runpy import run_path

import numpy as np

HERE = Path(__file__).resolve().parent
M = run_path(str(HERE / "acquire.py"))
READ = run_path(str(HERE / "read.py"))
CREW, A, B, C = (READ[k] for k in ("CREW", "A", "B", "C"))
D, E = READ["D"], READ["E"]


def ordinary(lab, grants):
    api = M["P"]
    source = lab.b
    initial = source.credit + source.debit
    indexes = [lab.ids[u] for u in grants]
    bank = api.reserve(source, indexes)
    api.advance_reserved(bank, indexes)
    assert bank.settled and not bank.remaining
    next_lab = M["copy"](bank, lab.ids)
    return next_lab, next_lab.pages(initial)


def acquire(width, priority, reverse, stop=C):
    base, ids = M["REST"]["opening"](width, priority, "left", True)
    if stop != C:
        # Set the withdrawn resident aside at preparation. Recording that
        # withdrawal in the opening also gives the independent unrestricted
        # queue the same inventory. The ensuing A flight is rechecked.
        stock = base.a.stock.copy()
        assert stop in (32676868, 32676893) and stock[ids[stop]] == 1
        stock[ids[stop]] -= 1
        stock[base.a.sink] += 1
        base = M["P"].Settlement(replace(base.a, stock=stock)).advance()
    prepared = {}
    for name in ("blank", "diverted", "refill"):
        lab, inbound = M["restored"](
            base, ids, "flight", "A" if name == "diverted" else ""
        )
        lab, probe = ordinary(lab, [32676891])
        if name == "refill":
            lab, direct = ordinary(lab, [stop])
            assert not direct
        prepared[name] = (lab, inbound, probe)
    blank = prepared["blank"][0]
    initial = blank.b.stock.copy()
    expected = initial.copy()
    expected[ids[stop]] += 1
    assert blank.b.stock[ids[stop]] == 0
    assert all(
        np.array_equal(prepared[k][0].b.stock, expected) for k in ("diverted", "refill")
    )
    fill = [u for u in CREW if blank.b.stock[ids[u]] == 0]
    rows = {}
    for name, (lab, inbound, probe) in prepared.items():
        start = M["survey"](lab)
        for u in fill:
            lab.funds(u, 1)
        observations = M["settle"](lab, reverse)
        rows[name] = dict(
            inbound=inbound,
            probe=probe,
            start=start,
            observations=observations,
            final=M["survey"](lab),
        )
    for u in CREW:
        blank.funds(u, 3)
    warm = M["settle"](blank, reverse)
    start = M["survey"](blank)
    blank.funds(stop, 4032)
    pulse = M["settle"](blank, reverse)
    return dict(
        fill=fill,
        cases=rows,
        warm=warm,
        start=start,
        repeat=pulse,
        final=M["survey"](blank),
    )


def main():
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions; --record creates a new archive.")
    rows = {}
    for priority in (False, True):
        for reverse in (False, True):
            trial = acquire(3, priority, reverse)
            assert acquire(5, priority, reverse) == trial
            rows[f"{int(priority)}/{int(reverse)}"] = trial
    raw = json.dumps(rows, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "third.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as handle:
            handle.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(
        "Diverted, absent and fresh C inputs reproduce at both priorities, orders and widths."
    )


if __name__ == "__main__":
    main()
