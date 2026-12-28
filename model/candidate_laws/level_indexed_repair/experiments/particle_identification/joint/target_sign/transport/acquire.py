"""Two signed fundings, one common receipt-triggered relay and one independent probe."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
import runpy
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
parent = runpy.run_path(str(HERE.parent / "acquire.py"))
lab, price, sphere = (parent[key] for key in ("lab", "price", "sphere"))
U, S, T, P, N = 32676887, 32676884, 32676880, 32676882, 32674317


def take(bare, ids, reporters, mode, change):
    stock = np.zeros_like(bare.a.stock)
    hand = np.zeros_like(bare.a.hand)
    mask = np.zeros_like(bare.a.mask)
    for u, tag in ((S, 1), (T, 1), (P, 2)):
        stock[ids[u]] = 1
        hand[ids[u]] = sphere.chart(u).index(U)
        mask[ids[u]] = tag
    shift = 1 - change if mode in ("turn", "local") else 0
    hand[ids[U]] = (sphere.chart(U).index(S) + shift) % 3
    cold = sphere.Settlement(
        replace(bare.a, stock=stock, hand=hand, mask=mask)
    ).advance()
    assert cold.settled and not lab["counts"](cold).any()
    if mode in ("live", "noassist"):
        grants = [U, U] + {1: [S, T], 0: [T, N], -1: [N, N]}[change]
    else:
        start = 1 + change if mode == "local" else 1
        grants = [S, T] + [U] * start + [N] * (2 - start)

    def give(prior, homes):
        indices = [ids[v] for v in homes]
        bank = sphere.reserve(prior, indices)
        sphere.advance_reserved(bank, indices, limit=0)
        return bank

    def try_issue(bank, u):
        before = lab["counts"](bank)
        status = int(lab["mounted"](bank, [ids[u]]))
        assert status in (0, 8)
        return [u, status, lab["delta"](bank, before)]

    def assess(bank):
        return dict(
            doors=lab["inventory"](bank, ids, reporters),
            work=price(bank, ids, [S, T, U, P, N]),
        )

    bank = give(cold, grants)
    row = dict(grants=grants, opening=assess(bank), relay=[])
    for donor in (S, T):
        check = try_issue(bank, donor)
        row["relay"].append(check)
        if check[1] == 8:
            if mode == "noassist":
                return row
            for u in (U, donor):
                check = try_issue(bank, u)
                row["relay"].append(check)
                assert check[1] == 0
    row["cut"] = assess(bank)
    row["shots"] = []
    for on in (False, True):
        grant = P if on else N
        cp = give(bank, [grant])
        probe = try_issue(cp, P) if on else None
        before = lab["counts"](cp)
        paid = 0
        while (status := int(lab["mounted"](cp, [ids[U]]))) == 0:
            paid += 1
        assert status == 8
        row["shots"].append(
            dict(
                grant=grant,
                probe=probe,
                work=lab["delta"](cp, before),
                paid=paid,
                status=status,
                final=assess(cp),
            )
        )
    return row


def run(width):
    old = json.loads(
        gzip.decompress(
            (HERE.parents[1] / "recurring_charge/books.json.gz").read_bytes()
        )
    )
    cases = {}
    for pr in (0, 1):
        bare, ids, _ = lab["apparatus"](width, pr, False, old["reporters"])
        for u in (S, T, P, U, N):
            assert all(
                bare.near[ids[u], i] == ids[v] for i, v in enumerate(sphere.chart(u))
            )
        for mode in ("live", "turn", "local", "noassist"):
            for change in (1, 0, -1):
                cases[f"{pr}/{mode}/{change}"] = take(
                    bare, ids, old["reporters"], mode, change
                )
    return cases


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions; --record creates the missing archive.")
    data = run(5)
    assert data == run(9)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(
        "24 relay and control preparations, matching native words on collars 5 and 9."
    )
