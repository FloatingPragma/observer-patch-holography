"""Two clocks on the same funded route with a longer comparison window."""

from dataclasses import replace
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
S = run_path(str(HERE / "settle.py"))
A, G = S["A"], S["G"]


EXPOSURES = {
    "winding": ((55733, 56503), 9, 680, 420),
    "phases": ((57241,), 11, 840, 818),
    "trains": ((59183,), 13, 960, 2398),
}


def capture(seeds, initial, horizon, unused):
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
    from argparse import ArgumentParser

    if not __debug__:
        sys.exit("Enable assertions.")
    parser = ArgumentParser()
    group = parser.add_mutually_exclusive_group()
    for flag, name in (("flexible", "phases"), ("trains", "trains")):
        group.add_argument("--"+flag, dest="selection", action="store_const", const=(name, False))
        group.add_argument("--record-"+flag, dest="selection", action="store_const", const=(name, True))
    selected, record = parser.parse_args().selection or (None, False)
    for name, setup in EXPOSURES.items():
        if selected is None or selected == name:
            A["save"](HERE / (name+".json.gz"), list(capture(*setup)), record)
