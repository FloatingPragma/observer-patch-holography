"""Insert a single paid question from the W clock before its selected S tick."""

from contextlib import contextmanager
from pathlib import Path
from runpy import run_path
from types import SimpleNamespace
import gzip
import json
import sys

HERE = Path(__file__).resolve().parent
MARKED = run_path(str(HERE.parent / "acquire.py"))
LAB = MARKED["BASE"]
W, S, PRE = MARKED["W"], MARKED["S"], MARKED["PRE"]


@contextmanager
def question(ids, due):
    fork = LAB["FORK"]
    native = LAB["DRIVE"]["native"]
    backend = native().advance
    state = {}
    w, s, p = map(ids.get, (W, S, PRE))

    def instrument(parent):
        bank = fork(parent)
        bank.stock[bank.a.sink] += 1
        state.update(bank=bank, initial_w=int(bank.credit[w] + bank.debit[w]))
        return bank

    def advance(*args):
        bank = state["bank"]
        if "marked" not in state:
            bank.mask[p] = 4
            state["marked"] = True
        observed = bank.words(w)[state["initial_w"] :]
        slot = list(bank.priority[w]).index(s) + 3
        if "ordered" not in state and sum(int(n) % 8 == slot for n in observed) == due:
            assert bank.stock[w] == 1 and bank.near[w, bank.hand[w]] == s
            bank.stock[bank.a.sink] -= 1
            bank.stock[w] += 1
            state["ordered"] = True
        old = int(bank.credit[s] + bank.debit[s])
        err = backend(*args)
        if "ordered" in state and "paid" not in state:
            receipt = list(bank.priority[s]).index(w) + 3
            if any(int(n) % 8 == receipt for n in bank.words(s)[old:]):
                bank.stock[s] -= 1
                bank.stock[bank.a.sink] += 1
                state["paid"] = True
        return err

    LAB["FORK"] = instrument
    LAB["DRIVE"]["native"] = lambda: SimpleNamespace(advance=advance)
    try:
        yield
        assert state["paid"]
    finally:
        LAB["FORK"] = fork
        LAB["DRIVE"]["native"] = native


def campaign(width):
    rows = {}
    for sense in (-1, 1):
        for source in ("direct", "mirror"):
            opened, ids = LAB["cut"](width, sense, source)
            cases = [("clock", 12)]
            if source == "mirror":
                cases += [("clock", 11), ("clock", 13), ("withheld", 12)]
            for mode, due in cases:
                with question(ids, due):
                    row = MARKED["shot"](opened, ids, mode)
                rows[f"{sense}/{source}/{mode}/{due}"] = row
    return rows


if __name__ == "__main__":
    assert __debug__ and sys.argv[1:] in ([], ["--record"])
    a = campaign(8)
    assert a == campaign(9)
    raw = json.dumps(a, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        path.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(f"Both collars reproduce {len(a)} fixed-priority final-contact exposures.")
