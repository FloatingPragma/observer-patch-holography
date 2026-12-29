"""One donor pays a three-grant budget before unattended native settlement."""

import argparse
from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
WAKE = run_path(str(HERE.parents[1] / "acquire.py"))


def acquire(width):
    rig = WAKE["LAB"]["RIG"]["prepare"](width)
    from engine import Settlement

    loc = rig["loc"]
    a, b, c = rig["homes"]
    base, first = rig["source_bank"]([a])
    assert not first and not base.credit.any() and not base.debit.any()
    hand = base.hand.copy()
    for h, s in ((b, 1), (c, 1), (30, 2)):
        hand[loc(h)] = (int(hand[loc(h)]) + s) % 3
    base = Settlement(
        replace(base.a, stock=base.stock.copy(), hand=hand, mask=base.mask.copy())
    ).advance()
    roster, collectors = {}, set()
    run = WAKE["LAB"]["instrument"](rig, roster, collectors)
    donors = (29, next(h for h in rig["groups"][2] if str(h).endswith("788060")))
    witnesses = (124, next(h for h in rig["groups"][6] if str(h).endswith("364114")))
    rows = {}
    for donor in donors:
        by_dose = {}
        for dose in (0, 1, 2, 3):
            arm = {}
            for name, marks in (
                ("plain", {}),
                ("tags", {b: 2, c: 4}),
                ("swapped", {b: 4, c: 2}),
            ):
                end, arm[name] = run(base, donor, dose, marks)
            end, plain = run(base, donor, dose, {})
            assert plain == arm["plain"]
            probed, probe = run(end, 115, 1, {})
            by_dose[dose] = dict(
                shots=arm,
                probe=probe,
                prices={
                    k: WAKE["prices"](rig, roster, bank, (a, b, c, *witnesses))
                    for k, bank in (("end", end), ("probed", probed))
                },
            )
        split = {}
        for name, marks in (
            ("plain", {}),
            ("tags", {b: 2, c: 4}),
            ("swapped", {b: 4, c: 2}),
        ):
            bank = base
            seq = []
            for j in range(3):
                bank, shot = run(bank, donor, 1, marks if j == 0 else {})
                seq.append(shot)
            split[name] = seq
        rows[donor] = dict(budgets=by_dose, split=split)
    return dict(
        donors=donors,
        homes=[a, b, c],
        witnesses=witnesses,
        rows=rows,
        roster=roster,
        collectors=sorted(collectors),
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        raise SystemExit("Enable assertions.")
    data = acquire(14)
    assert data == acquire(18)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    dest = HERE / "books.json.gz"
    if args.record:
        tmp = dest.with_suffix(".tmp")
        tmp.write_bytes(gzip.compress(raw, mtime=0))
        tmp.replace(dest)
    assert gzip.decompress(dest.read_bytes()) == raw
    print(
        "Unattended three-grant budget, two padded Level 202 collars, all controls match."
    )
