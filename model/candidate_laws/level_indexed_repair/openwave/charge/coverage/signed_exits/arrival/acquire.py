"""Record the lone moving payment, local books and all carried fields."""

import gzip
import json
import sys
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
lab = run_path(str(HERE.parent / "acquire.py"))
workers = range(38)
advance, reserve, date, tapes = (
    lab[k] for k in ("advance", "reserve", "date", "tapes")
)


def observe(cold, opening, u, reverse, limited):
    bank = reserve(cold, [u])
    begin = date(cold)
    packets = []
    if limited:
        advance(bank, [u], limit=0, reverse=reverse)
        while not bank.settled:
            # In this preparation at most one payer can afford a task.
            free = [i for i in workers if bank.stock[i] > 1]
            old = int(bank.debit.sum())
            if free:
                (payer,) = free
                packet = [
                    payer,
                    *bank.known[payer].tolist(),
                    *bank.page[payer].tolist(),
                ]
            bank.advance(limit=1, reverse=reverse)
            if int(bank.debit.sum()) > old:
                assert free and int(bank.debit.sum()) == old + 1
                packets.append(packet)
    else:
        advance(bank, [u], reverse=reverse)
    assert bank.settled
    assert bank.funding_log == {(u, int(begin[u])): (1,)}
    books = []
    for w in workers:
        journal = list(bank.journal(w))
        length = len(opening[w])
        assert journal[:length] == opening[w]
        books.append(journal[length:])
    return [tapes(bank, workers, begin), books], packets


def acquire():
    cold = lab["R"]["LAB"]["native_open"](5007, False)
    opening = [list(cold.journal(w)) for w in workers]
    data = []
    for u in workers:
        view, trace = observe(cold, opening, u, False, True)
        assert observe(cold, opening, u, True, True) == (view, trace)
        assert observe(cold, opening, u, False, False) == (view, [])
        data.append([*view, trace])
    return dict(
        opening=opening,
        mask=cold.mask[:38].tolist(),
        known=cold.known[:38].tolist(),
        pages=cold.page[:38].tolist(),
        flights=data,
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record only for a new archive.")
    raw = json.dumps(acquire(), sort_keys=True, separators=(",", ":")).encode()
    target = HERE / "books.json.gz"
    if sys.argv[1:] and not target.exists():
        with target.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(target.read_bytes()) == raw
    print("38 native releases, matched uninterrupted and reversed traces.")
