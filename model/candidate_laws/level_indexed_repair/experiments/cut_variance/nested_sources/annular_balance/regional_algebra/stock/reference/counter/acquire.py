"""Deliver the elapsed source credits at 5 and 18 to observer 0 by native payments."""
from argparse import ArgumentParser
from array import array
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
STOCK = HERE.parents[1]
ANN = STOCK.parents[1]
FUNDS = {3: 6, 5: 12, 18: 15, 7: 15}


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def mount(law, pay, source, opening, hold7):
    # Both saved values are local. Neither reporter reads another observer's history.
    sealed = {h: int(source.credit[h] - opening[h]) for h in (5, 18)}
    start = {h: len(source.words(h)) for h in (3, 5, 18, 7)}
    bank = law["reserve"](source, FUNDS)
    law["advance_reserved"](bank, FUNDS, limit=0)
    for h, amount in FUNDS.items():
        assert bank.funding_log[h, start[h]][-1] == amount
        assert bank.stock[h] == 1 + amount and len(bank.words(h)) == start[h]

    def turns(h, number):
        assert number > 0
        pay(bank, array("i", [h] * (3*number)))

    turns(3, 1)
    assert len(bank.words(5)) == start[5]
    turns(5, 1+sealed[5])
    assert len(bank.words(18)) == start[18]
    turns(18, 1+sealed[18])
    slot = 3 + list(bank.priority[7]).index(18)
    heard = sum((int(w) & 7) == slot for w in bank.words(7)[start[7]:])
    if not hold7 and heard:
        turns(7, heard)
    turns(3, 1)
    return law["paid_words"](source, bank)


def run():
    cut = ANN.parents[1]
    law = run_path(str(cut/"acquire.py"))
    pay = run_path(str(cut/"source_telemetry/held_work/measure.py"))["pay"]
    old = load(STOCK/"parity/fresh/books.json.gz")["1525"]["arms"]
    root = law["Settlement"](law["prepare"](202, seed=1525, stock=4, reverse_priority=True)).advance()
    assert root.settled
    homes = (0, 3, 5, 7, 18)
    opening = {h: int(root.credit[h]) for h in homes}
    rows = {}
    for mask in range(8):
        optional = [h for j, h in enumerate((9, 4, 6)) if mask & (1 << j)]
        for donor in (0, 3):
            key = f"{mask}/{donor}"
            source = law["settle"](root, [donor, *optional])
            assert source.settled and (source.stock[source.a.active] == 1).all()
            assert law["paid_words"](root, source) == old[key]["source"]
            rows[key] = dict(
                sourceEnd={h: int(source.credit[h]) for h in homes},
                reports={mode: mount(law, pay, source, opening, mode == "hold7")
                         for mode in ("ordinary", "hold7")},
            )
    return dict(opening=opening, rows=rows)


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    raw = json.dumps(run(), sort_keys=True, separators=(",", ":")).encode()
    archive = HERE/"books.json.gz"
    if args.record:
        archive.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(archive.read_bytes()) == raw
    print("Reacquired both paid reporting windows on all 16 original 1525 preparations.")
