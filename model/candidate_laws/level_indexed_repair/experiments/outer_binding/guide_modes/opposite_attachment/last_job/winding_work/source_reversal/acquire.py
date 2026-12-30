"""Read six task prices, change the free capture, and send a fresh probe after it."""

from pathlib import Path
from runpy import run_path
import gzip
import json
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parents[1] / "acquire.py"))
G, PAY = LAB["G"], LAB["PAY"]
FACE = (419, 482, 555, 632, 559, 486)
ENDS = {874: (3598, 3415), 878: (2232, 2093)}
BUYER, SPARE, DUMMY = 195, 203, 6400


def cut(bank):
    return bank.debit + bank.credit


def setup(parent, advance, forward, ends):
    settings = [BUYER] * 3 + [BUYER if advance else SPARE]
    fill = ends[0] if forward else DUMMY
    bank = G["reserve"](parent, {BUYER: 4, SPARE: 1, fill: 1})
    start = cut(bank)
    for u in settings:
        v = bank.a.near[u, bank.hand[u]]
        G["advance_reserved"](bank, [u], limit=0)
        assert PAY["mounted"](bank, [u]) == 0
        # Collect this commissioning deposit immediately.
        bank.stock[v] -= 1
        bank.stock[bank.a.sink] += 1
    assert np.array_equal(bank.stock[: bank.a.sink], parent.stock[: bank.a.sink])
    assert bank.stock[fill] == 0
    G["advance_reserved"](bank, [fill], limit=0)
    return bank, PAY["words"](bank, start)


def snapshot(bank, ends):
    return {
        "sellers": {str(u): LAB["buy"](bank, u, 6) for u in FACE},
        "ends": {str(u): LAB["buy"](bank, u, 1) for u in ends},
    }


def probe(parent, reverse):
    bank = G["reserve"](parent, [421])
    assert bank.stock[421] == 1
    start = cut(bank)
    G["advance_reserved"](bank, [421], limit=0)
    bank.advance(reverse=reverse)
    free = PAY["words"](bank, start)
    bank = G["reserve"](parent, {421: 1, 636: 3})
    G["advance_reserved"](bank, [421], limit=0)
    while not bank.settled and bank.credit[559] == parent.credit[559]:
        bank.advance(limit=1, reverse=reverse)
    gated = PAY["words"](bank, start)
    mark = cut(bank)
    G["advance_reserved"](bank, {636: 3}, limit=0)
    assert PAY["mounted"](bank, [636] * 3) == 0
    notice = PAY["words"](bank, mark)
    assert bank.credit[559] == mark[559] - bank.debit[559] + 1
    basket = LAB["buy"](bank, 559, 3)
    mark = cut(bank)
    accepted = 0
    for _ in range(2):
        status = PAY["mounted"](bank, [559])
        if status == 8:
            break
        assert status == 0
        accepted += 1
    return dict(
        free=free,
        gated=gated,
        notice=notice,
        basket=basket,
        accepted=accepted,
        sale=PAY["words"](bank, mark),
    )


def run(parent, dose, advance, forward, release, reverse):
    ends = ENDS[dose]
    bank, alignment = setup(parent, advance, forward, ends)
    opening = snapshot(bank, ends)
    start = cut(bank)
    if release:
        bank.advance(reverse=reverse)
    else:
        # The original job is withheld as one collected unit only on the blank.
        bank.stock[BUYER] -= 1
        bank.stock[bank.a.sink] += 1
    flight = PAY["words"](bank, start)
    closed = snapshot(bank, ends)
    return dict(
        alignment=alignment,
        opening=opening,
        flight=flight,
        closed=closed,
        probe=probe(bank, reverse),
    )


def capture():
    cases, preparations, chart = {}, {}, {}
    for n in ENDS:
        parent, src, buy = LAB["prepared"](202, n)
        mesh = parent.a
        assert buy == BUYER
        preparations[n] = PAY["words"](parent)
        for advance in (False, True):
            for forward in (False, True):
                for release in (False, True):
                    args = parent, n, advance, forward, release
                    row = run(*args, reverse=False)
                    assert row == run(*args, reverse=True)
                    key = f"{n}/{int(advance)}/{int(forward)}/{int(release)}"
                    cases[key] = row

    # Include all booked stations and their doors, including the collecting sink.
    def sites_in(t):
        if isinstance(t, dict):
            for key, val in t.items():
                if isinstance(key, str) and key.isdecimal():
                    yield int(key)
                yield from sites_in(val)

    for u in set(sites_in(cases)) | set(sites_in(preparations)) | {DUMMY, *FACE}:
        if u != mesh.sink:
            chart[str(u)] = [mesh.near[u].tolist(), mesh.priority[u].tolist()]
    return dict(
        cases=cases, preparations=preparations, chart=chart, sink=mesh.sink, source=src
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Run with assertions. Use --record for the first acquisition.")
    path = HERE / "books.json.gz"
    raw = json.dumps(capture(), sort_keys=True, separators=(",", ":")).encode()
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(
        "Sixteen full releases and controls reproduced under both service enumerations."
    )
