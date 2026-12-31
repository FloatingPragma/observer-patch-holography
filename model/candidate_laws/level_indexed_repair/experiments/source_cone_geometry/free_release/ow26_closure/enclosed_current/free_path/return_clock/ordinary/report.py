"""Install three local reporters on the registered native flights."""

from pathlib import Path
from runpy import run_path
import json
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "acquire.py"))
A = LAB["A"]
SITES = {85: 1, 100: 2, 106: 4}
START = 8


class Reports:
    """A witness can switch on only after locally receiving the launch bit."""

    def __init__(self, base):
        self.cursor = {h: len(base.words(h)) for h in SITES}

    def launch(self, bank):
        assert not bank.mask.any()
        bank.mask[2] |= START

    def receive(self, bank):
        for h, bit in SITES.items():
            n = int(bank.credit[h]+bank.debit[h])
            if n > self.cursor[h]:
                for tag in bank.words(h)[self.cursor[h]:n]:
                    if tag % 8 >= 3 and (tag//8) & START:
                        bank.mask[h] |= bit
                self.cursor[h] = n


def single(base, buyer, reverse, mode):
    bank = A["reserve"](base, {buyer: 1})
    reports = Reports(base)
    if mode == "place":
        for h, bit in SITES.items():
            bank.mask[h] |= bit
    if mode == "trigger":
        reports.launch(bank)
    A["advance_reserved"](bank, {buyer: 1}, limit=0)
    while not bank.settled:
        bank.advance(limit=1, reverse=reverse)
        if mode in ("trigger", "silent"):
            reports.receive(bank)
    cut = base.credit+base.debit
    return bank, {str(h): bank.words(h)[int(cut[h]):].tobytes().hex()
                  for h in np.flatnonzero(bank.credit + bank.debit != cut)}


def run(base, eligible, reverse):
    start, receipts = LAB["shot"](base, 3, 96, reverse=reverse)
    assert receipts == LAB["PRE"]["setup"]("202/2026", 3, 96)[0]
    rows = {}
    for h in eligible:
        early, events = single(start, h, reverse, "place")
        cold, ordinary = single(start, h, reverse, "plain")
        rows[str(h)] = {
            "early_purchase": events,
            "early": single(early, 2, reverse, "plain")[1],
            "purchase": ordinary,
            "late": single(cold, 2, reverse, "place")[1],
            "started": single(cold, 2, reverse, "trigger")[1],
            "silent": single(cold, 2, reverse, "silent")[1],
        }
        for record, trigger in (("clock", 11), ("alone", 0)):
            rows[str(h)][record] = LAB["MOTOR"]["release"](
                cold, 1, trigger, reverse, 270, 0, reports=Reports(cold))
    return rows


def main(record):
    base = LAB["opening"]("202/2026")
    paths = json.loads((HERE / "forecast.json").read_bytes())["3"]["paths"]
    eligible, _ = LAB["PRE"]["classify"]({int(h): row for h, row in paths.items()})
    data = run(base, eligible, False)
    assert data == run(base, eligible, True)
    print(len(data), "matching sets of ordinary and clocked releases")
    LAB["save"](HERE / "signals.json.gz", data, record)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record only on first acquisition.")
    main(bool(sys.argv[1:]))
