"""Close the signed packet and its bypass to the same local work and ready doors."""

from collections import Counter
from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
PACKET = HERE.parents[1]
BASE = run_path(str(PACKET / "acquire.py"))
S, counts, mounted, delta = (BASE[k] for k in ("S", "counts", "mounted", "delta"))


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def positive_bill(closing, chart, owners):
    bill = Counter()
    for name, raw in closing["book"].items():
        if int(name) in owners:
            for word in bytes.fromhex(raw):
                if word < 3:
                    v = chart[name][0][word]
                    if v not in owners:
                        bill[v] += 1
    bill.subtract({int(u): n for u, n in closing["grants"].items()})
    return bill


def acquire(width):
    archive = load(PACKET / "books.json.gz")
    mesh, ids, original = BASE["OLD"]["LAB"]["setup"](202, width)
    sites, chart = archive["sites"], archive["chart"]
    assert sites == original["sites"]
    names = {i: u for u, i in ids.items()}

    def grant(bank, extra):
        funds = {ids[u]: n for u, n in extra.items() if n}
        child = S.reserve(bank, funds)
        S.advance_reserved(child, funds, limit=0)
        return child

    def quote(bank, u):
        for n in (0, 1):
            trial = grant(bank, {u: n})
            start = counts(trial)
            status = mounted(trial, [ids[u]])
            ticket = delta(trial, start)
            if status == 0:
                return [n, ticket]
            assert status == 8 and not ticket
        raise AssertionError("Station did not pay with one grant.")

    def close(bank, owners, final, quotes, reverse):
        remaining, supplied = {}, {}
        arrivals = Counter()
        for u in owners:
            price, ticket = quotes[str(u)]
            first = bytes.fromhex(ticket[str(u)])[0]
            doors = chart[str(u)][0]
            n = 4 + (doors.index(final[u]) - first) % 3
            remaining[u] = n
            arrivals.update(doors[(first + j) % 3] for j in range(n))
        for u in owners:
            supplied[u] = 1 + remaining[u] - arrivals[u] - (2 - quotes[str(u)][0])
            assert supplied[u] >= 0
        active = grant(bank, supplied)
        before = counts(active)
        order = owners[::-1] if reverse else owners
        while any(remaining.values()):
            ready = [u for u in order if remaining[u] and active.stock[ids[u]] > 1]
            assert ready
            assert mounted(active, [ids[u] for u in ready]) == 0
            for u in ready:
                remaining[u] -= 1
        return {
            "grants": {str(u): n for u, n in supplied.items()},
            "book": delta(active, before),
            "closed": {str(u): quote(active, u) for u in owners},
        }

    rows = {}
    calibration_recipes = set()
    for i in (1, 3, 5):
        s, a, x, y = [sites[(i + k) % 6] for k in range(4)]
        rs, ra, prev = sites[6 + i], sites[6 + (i + 1) % 6], sites[(i - 1) % 6]
        stock, hand = np.zeros_like(mesh.stock), np.zeros_like(mesh.hand)
        stock[[ids[u] for u in sites[:12]]] = 1
        stock[[ids[u] for u in (s, rs, prev, ra)]] = 0
        hand[[ids[u] for u in sites[:12]]] = original["initial"]
        for u, v in ((a, ra), (s, rs), (x, y), (y, x)):
            hand[ids[u]] = S.chart(u).index(v)
        cold = S.Settlement(
            replace(mesh, stock=stock, hand=hand, mask=np.zeros_like(mesh.mask))
        ).advance()
        source = grant(cold, Counter([a, a, s, s]))
        assert mounted(source, [ids[u] for u in (a, a, s, s)]) == 0
        old = counts(source)
        source.advance()
        assert not delta(source, old)
        bypass = grant(cold, Counter([ra, s, rs, prev]))
        bypass.advance()
        reference = {}
        for mode, ready, donor in (
            ("blank", bypass, None),
            ("flight", source, s),
            ("local", bypass, x),
        ):
            base = counts(ready)
            bank = grant(ready, {donor: 1} if donor is not None else {})
            offset = {"flight": 0, "local": 2, "blank": 2}[mode]
            for cut in range(offset, 5):
                if cut > offset:
                    before = int(bank.debit.sum())
                    while int(bank.debit.sum()) == before:
                        assert not bank.settled
                        bank.advance(limit=1)
                    assert int(bank.debit.sum()) == before + 1
                if cut < 2:
                    continue
                quotes = {str(u): quote(bank, u) for u in (x, y)}
                row = {"science": delta(bank, base), "quotes": quotes, "assays": {}}
                source_row = archive["rows"][
                    f"{i}/0/{'both' if mode == 'flight' else 'bypass'}"
                ]
                if mode != "blank":
                    orig = source_row["science" if mode == "flight" else "localX"][
                        "cuts"
                    ][cut - offset]["book"]
                    assert row["science"] == orig
                for side in ("rim", "ring"):
                    final = (
                        {x: sites[6 + (i + 2) % 6], y: sites[6 + (i + 3) % 6]}
                        if side == "rim"
                        else {x: a, y: sites[(i + 4) % 6]}
                    )
                    for label, owners in (("X", [x]), ("Y", [y]), ("pair", [x, y])):
                        for rev in (False, True) if label == "pair" else (False,):
                            key = f"{side}/{label}/{int(rev)}"
                            test = close(bank, owners, final, quotes, rev)
                            row["assays"][key] = test
                            bill = positive_bill(test, chart, owners)
                            if mode == "blank":
                                reference[key] = bill
                            else:
                                bill.subtract(reference[key])
                                for sign in (-1, 1):
                                    recipe = tuple(
                                        max(0, sign * bill[u]) for u in sites[:12]
                                    )
                                    calibration_recipes.add(recipe)
                rows[f"{i}/{mode}/{cut}"] = row
                if mode == "blank":
                    break

    # Directly fund a second physical mounting with each bill (or its negative
    # part). Its twelve outer catchers accumulate every receipt. Their purchases
    # are held until the bill has cleared the inner twelve.
    stock = np.zeros_like(mesh.stock)
    stock[[ids[u] for u in sites]] = 1
    hands = np.zeros_like(mesh.hand)
    hands[[ids[u] for u in sites[:12]]] = original["initial"]
    cold = S.Settlement(
        replace(mesh, stock=stock, hand=hands, mask=np.zeros_like(mesh.mask))
    ).advance()
    # Include independent calibration of one local grant at each site.
    calibration_recipes.update(tuple(int(i == j) for i in range(12)) for j in range(12))
    payout = {}
    for recipe in sorted(calibration_recipes):
        dose = 2310 if any(recipe[6:]) else 770
        funds = {u: n * dose for u, n in zip(sites, recipe) if n}
        bank = grant(cold, funds)
        active = [ids[u] for u in sites[:12]]
        while True:
            batch = [j for j in active for _ in range(min(3, int(bank.stock[j]) - 1))]
            if not batch:
                break
            assert mounted(bank, batch) == 0
        assert all(bank.hand[ids[u]] == hands[ids[u]] for u in sites[:12])
        assert all(bank.stock[j] == 1 for j in active)
        books = delta(bank, counts(cold))
        assert set(map(int, books)) <= set(sites)
        payout[",".join(map(str, recipe))] = [dose, books]
    assert all(
        [names[j] for j in mesh.priority[ids[u]] if j >= 0] == chart[str(u)][1]
        for u in sites
    )
    return dict(sites=sites, rows=rows, payout=payout)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use assertions. --record creates a missing archive.")
    data = acquire(4)
    assert data == acquire(6)
    raw = json.dumps(data, separators=(",", ":"), sort_keys=True).encode()
    out = HERE / "books.json.gz"
    if sys.argv[1:] and not out.exists():
        with out.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(out.read_bytes()) == raw
    print(
        len(data["rows"]),
        "cut panels and",
        len(data["payout"]),
        "remote payout programs match on both collars.",
    )
