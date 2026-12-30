"""Purchase four native work columns while the single travelling grant is parked."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
PREPARATIONS = run_path(str(HERE.parent / "openings.py"))


def survey(family, arm, width):
    opened = PREPARATIONS["opening"](family, arm, width)
    parent, ids, sites = (opened[k] for k in ("bank", "ids", "sites"))
    a = ids[sites[0]]
    sink = parent.a.sink
    names = {i: u for u, i in ids.items()}
    with PREPARATIONS["preparation_imports"]():
        from continuation import advance_reserved, reserve
    before = parent.credit + parent.debit
    assert int(parent.stock[a]) == 2 and not parent.remaining
    rows, roster, meter = {}, {}, {}
    for buyer in (None, *sites):
        grants = [] if buyer is None else [ids[buyer]] * 96
        bank = reserve(parent, grants)
        assert np.array_equal(bank.progress, parent.progress)
        # Hold the existing unit in the reservation ledger. The first later
        # admission at A releases it; the science cut is never rewound.
        bank.stock[a] -= 1
        bank.remaining[a] += 1
        advance_reserved(bank, grants)
        assert bank.settled and bank.remaining == {a: 1}
        assert max(bank.stock[:sink]) <= 1
        book = PREPARATIONS["book_delta"](before, bank, ids)
        loss = int(bank.stock[sink] - parent.stock[sink])
        assert (
            int((bank.debit - parent.debit).sum() - (bank.credit - parent.credit).sum())
            == loss
        )
        for item in set(map(int, book)) | set(sites):
            j = ids[item]
            roster[str(item)] = [
                [names.get(int(v)) for v in bank.near[j]],
                [names[int(v)] for v in bank.priority[j] if v >= 0],
            ]
            meter[str(item)] = [
                int(parent.stock[j]) - int(j == a),
                int(parent.hand[j]),
                int(parent.credit[j]),
                int(parent.debit[j]),
            ]
        closing = [
            int(bank.stock[a]),
            int(bank.hand[a]),
            int(bank.credit[a]),
            int(bank.debit[a]),
        ]
        # Return custody at the same receiver before any new service.
        advance_reserved(bank, [a], limit=0)
        assert not bank.remaining and int(bank.stock[a]) == closing[0] + 1
        assert PREPARATIONS["book_delta"](before, bank, ids) == book
        next_ticket = {}
        if buyer is None:
            assert not book and not loss
            old = bank.credit + bank.debit
            while not bank.debit[a] > parent.debit[a]:
                assert not bank.settled
                bank.advance(limit=1)
            next_ticket = PREPARATIONS["book_delta"](old, bank, ids)
            assert set(map(int, next_ticket)) == set(sites[:2])
        rows["off" if buyer is None else str(buyer)] = {
            "words": book,
            "loss": loss,
            "closing": closing,
            "returned": closing[0] + 1,
            "next": next_ticket,
        }
    return dict(
        path=opened["path"],
        prefix=opened["prefix"],
        sites=sites,
        phase=int(parent.progress[0]) % 2,
        meter=meter,
        roster=roster,
        rows=rows,
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    data = {}
    for f, arms, widths in (
        ("gravity", ("blank", "C3", "direct"), (14, 18)),
        ("optical", (-1, 1), (3, 4)),
    ):
        for arm in arms:
            for width in widths:
                data[f"{f}/{arm}/{width}"] = survey(f, arm, width)
                print(f, arm, width, flush=True)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    target = HERE / "books.json.gz"
    if sys.argv[1:] and not target.exists():
        with target.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(target.read_bytes()) == raw
