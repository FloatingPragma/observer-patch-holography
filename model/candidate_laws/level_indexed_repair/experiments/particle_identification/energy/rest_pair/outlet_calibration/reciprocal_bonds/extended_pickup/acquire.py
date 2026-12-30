"""Open eight neighbours around the original B trap and collect at N and K."""

import argparse
import gzip
import json
from itertools import product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parents[1] / "acquire.py"))
READ = run_path(str(HERE / "read.py"))
CREW, B, DOSE = (READ[k] for k in ("CREW", "B", "DOSE"))
P = LAB["P"]
OUT = tuple(sorted({v for u in CREW for v in P.chart(u)} - set(CREW)))


def copy(lab):
    meter = LAB["METER"]
    return meter["Lab"](
        meter["clone"](lab.b, lab.ids, roster=(*CREW, *OUT), space=22000), lab.ids
    )


def survey(lab):
    result = []
    for u in CREW:
        fork = copy(lab)
        fork.funds(u, 2)
        fork.command([fork.ids[u]])
        result.append([2, *fork.ticket(u)[:4]])
    return result


def settle(lab, reverse):
    start = LAB["current"](lab)
    order = tuple(reversed(CREW)) if reverse else CREW
    while True:
        jobs = []
        for u in order:
            i = lab.ids[u]
            jobs.extend([i] * max(0, int(lab.b.stock[i]) - 1))
        if not jobs:
            break
        lab.command(jobs)
    assert all(lab.b.stock[lab.ids[u]] == 1 for u in CREW)
    return lab.pages(start)


def panel(width, priority, reverse, *, redemption=None):
    base, ids = LAB["REST"]["opening"](width, priority, "normal", True)
    blank, inbound = LAB["restored"](base, ids, "flight", "")
    assert not inbound
    roster = {
        u: [
            P.chart(u),
            [blank.names[int(i)] for i in blank.b.priority[ids[u]] if i >= 0],
        ]
        for u in (*CREW, *OUT)
    }
    fill = [u for u in CREW if blank.b.stock[ids[u]] == 0]
    small = {}
    for name, kind, arm in (
        ("blank", "flight", ""),
        ("flight", "flight", "B"),
        ("local", "local", "B"),
    ):
        source, capture = LAB["restored"](base, ids, kind, arm)
        fork = copy(source)
        start = survey(fork)
        for u in fill:
            fork.funds(u, 1)
        paid = settle(fork, reverse)
        small[name] = dict(capture=capture, start=start, paid=paid, final=survey(fork))
    bank = copy(blank)
    for u in fill:
        bank.funds(u, 1)
    for u in CREW:
        bank.funds(u, 3)
    warm = settle(bank, reverse)
    before = survey(bank)
    cut = int(LAB["current"](bank)[ids[B]])
    bank.funds(B, DOSE)
    paid = settle(bank, reverse)
    if redemption is not None:
        redemption(bank, warm, paid)
    return dict(
        roster=roster,
        fill=fill,
        singles=small,
        warm=warm,
        before=before,
        admission=[B, cut, DOSE],
        paid=paid,
        final=survey(bank),
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("Enable assertions.")
    rows = {}
    for width, priority, reverse in product((3, 5), (False, True), (False, True)):
        rows[f"{width}/{int(priority)}/{int(reverse)}"] = panel(
            width, priority, reverse
        )
    raw = json.dumps(rows, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if args.record:
        with path.open("xb") as dest:
            dest.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("Eight independent panels reproduced.")


if __name__ == "__main__":
    main()
