"""Two clocks on the same funded route with a longer comparison window."""

from dataclasses import replace
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
S = run_path(str(HERE / "settle.py"))
A, G = S["A"], S["G"]


def capture(flexible):
    if flexible:
        seeds, initial, horizon, unused = (57241,), 11, 840, 818
    else:
        seeds, initial, horizon, unused = (55733, 56503), 9, 680, 420
    for seed in seeds:
        for flip in (False, True):
            a = A["prepare"](level=3, placement=1, seed=seed, stock=initial, reverse_priority=flip)
            S["shortest"](a)
            stock = S["budget"](a, None, horizon)
            stock[0] += unused
            assert stock.sum() == a.stock.sum() == 2550*initial
            opening = replace(a, stock=stock)
            bank = A["Settlement"](opening).advance()
            reverse = A["Settlement"](opening).advance(reverse=True)
            assert bank.settled and reverse.settled
            assert bank.fingerprint() == reverse.fingerprint()
            contacts = {h: [a.near[h].tolist(), a.priority[h].tolist()] for h in G["MAIN"]}
            words = {h: bytes(bank.words(h)[:6*horizon]).hex() for h in contacts}
            print(seed, flip, flush=True)
            yield dict(seed=seed, reverse=flip, contacts=contacts, words=words,
                       digest=bank.fingerprint())


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--flexible"], ["--record-flexible"]):
        sys.exit("Enable assertions. Use --flexible to check only the second exposure.")
    if not sys.argv[1:]:
        A["save"](HERE / "winding.json.gz", list(capture(False)), False)
    A["save"](HERE / "phases.json.gz", list(capture(True)), "--record-flexible" in sys.argv)
