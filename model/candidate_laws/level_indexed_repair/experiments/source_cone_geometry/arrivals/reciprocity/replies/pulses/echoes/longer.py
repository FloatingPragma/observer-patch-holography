"""Two clocks on the same funded route with a longer comparison window."""

from dataclasses import replace
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
S = run_path(str(HERE / "settle.py"))
A, G = S["A"], S["G"]


def capture():
    for seed in (55733, 56503):
        for flip in (False, True):
            a = A["prepare"](level=3, placement=1, seed=seed, stock=9, reverse_priority=flip)
            S["shortest"](a)
            stock = S["budget"](a, None, 680)
            assert stock.sum() == 2550+19980
            stock[0] += 420
            assert stock.sum() == a.stock.sum() == 22950
            opening = replace(a, stock=stock)
            bank = A["Settlement"](opening).advance()
            reverse = A["Settlement"](opening).advance(reverse=True)
            assert bank.settled and reverse.settled
            assert bank.fingerprint() == reverse.fingerprint()
            contacts = {h: [a.near[h].tolist(), a.priority[h].tolist()] for h in G["MAIN"]}
            words = {h: bytes(bank.words(h)[:6*680]).hex() for h in contacts}
            print(seed, flip, flush=True)
            yield dict(seed=seed, reverse=flip, contacts=contacts, words=words,
                       digest=bank.fingerprint())


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        sys.exit("Enable assertions. Use --record only for a new archive.")
    A["save"](HERE / "winding.json.gz", list(capture()), bool(sys.argv[1:]))
