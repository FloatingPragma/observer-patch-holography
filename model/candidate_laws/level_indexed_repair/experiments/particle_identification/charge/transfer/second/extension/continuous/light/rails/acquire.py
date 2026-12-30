"""Give Y a single batch as soon as the second receipt arrives."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
lab = run_path(str(HERE.parent / "acquire.py"))
P, Y, IN, RAILS = (lab[k] for k in ("P", "Y", "IN", "RAILS"))
PANEL = sorted(
    set(lab["TESTED"] + lab["GUIDE"][-2:] + sum(RAILS, []) + [32674317, 32676882])
)


def setup(width, turn, rail, aligned):
    cold, ids = lab["prepare"](width, turn, rail, False)
    if aligned:
        hand = cold.hand.copy()
        for arm in RAILS:
            for u, v in zip(arm, arm[1:] + [Y]):
                hand[ids[u]] = P.chart(u).index(v)
        cold = P.Settlement(replace(cold.a, hand=hand)).advance()
    ready, fill = lab["payment"](cold, ids, IN)
    return ready, ids, fill


def additions(bank, start):
    return {
        str(2 * bank.a.names[i // 2] + int(i) % 2): bank.words(i)[int(start[i]) :]
        .tobytes()
        .hex()
        for i in np.flatnonzero(bank.credit + bank.debit != start)
    }


def query(at_y, ids, n):
    funds = [ids[Y]] * n
    trial = P.reserve(at_y, funds)
    P.advance_reserved(trial, funds, limit=0)
    cuts = []
    while not trial.settled:
        start = trial.debit + trial.credit
        trial.advance(limit=1)
        if entries := additions(trial, start):
            cuts.append(entries)
    return cuts


def trial(caught, ids, start, length, roster, heads, key):
    def price(bank):
        return lab["prices"](bank, ids, PANEL, roster, through_cost=True)

    fund = [ids[start]]
    bank = P.reserve(caught, fund)
    # Skip the known prefix in bulk. Check the triggering event on its own.
    idle = (int(bank.progress[0]) - fund[0]) % 2
    P.advance_reserved(bank, fund, limit=length + idle - 1)
    i = ids[Y]
    assert bank.credit[i] == 1 and not bank.debit[i]
    bank.advance(limit=1)
    assert bank.credit[i] == 2 and not bank.debit[i] and not bank.settled
    head = additions(bank, caught.credit + caught.debit)
    assert heads.setdefault(key, head) == head
    return dict(
        prices=[price(caught), price(bank)],
        queries=[query(bank, ids, n) for n in range(10)],
    )


def run(width):
    cases, roster, heads = {}, {}, {}
    for turn in (1, -1):
        for rail in (0, 1):
            for aligned in (False, True):
                ready, ids, fill = setup(width, turn, rail, aligned)
                arrivals = [
                    (
                        "aligned" if aligned else "original",
                        1940,
                        5169 if turn == 1 else 5171,
                    )
                ]
                if aligned and turn == 1 and rail == 0:
                    # Same opening, same receivers. Only the admitted grant moves.
                    arrivals += [
                        ("near0", RAILS[0][1], 2),
                        ("near1", RAILS[1][1], 2),
                        ("inlet", RAILS[0][-1], 1),
                    ]
                for source in lab["SOURCES"]:
                    caught, catch = lab["payment"](ready, ids, source)
                    for mode, start, length in arrivals:
                        key = f"{turn}/{rail}/{mode}"
                        result = trial(caught, ids, start, length, roster, heads, key)
                        cases[f"{key}/{source}"] = dict(
                            fill=fill, catch=catch, **result
                        )
    return dict(cases=cases, roster=roster, heads=heads)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use assertions. --record creates a missing archive.")
    data = run(4)
    assert data == run(5)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("33 landings, 330 queries and 66 panels agree at both collars.")
