"""Move a paid two-station source across the static ring without funding the flight."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
OLD = run_path(str(HERE.parent / "acquire.py"))
S, SERVICE = OLD["S"], OLD["SERVICE"]
counts, delta, mounted = (SERVICE[k] for k in ("counts", "delta", "mounted"))


def acquire(width):
    mesh, ids, orig = OLD["LAB"]["setup"](202, width)
    sites = orig["sites"]
    ring = sites[:6]
    names = {i: u for u, i in ids.items()}
    charts = dict(orig["chart"])

    def tape(bank, before):
        z = delta(bank, before)
        for h in z:
            u = int(h)
            doors = [
                list(S.chart(u)),
                [names[int(i)] for i in mesh.priority[ids[u]] if i >= 0],
            ]
            assert charts.setdefault(h, doors) == doors
        return z

    def grant(parent, grants):
        funds = [ids[h] for h in grants]
        cp = S.reserve(parent, funds)
        S.advance_reserved(cp, funds, limit=0)
        return cp

    def spend(bank, h):
        before = counts(bank)
        assert mounted(bank, [ids[h]]) == 0
        return tape(bank, before)

    def settled(bank):
        before = counts(bank)
        bank.advance()
        assert bank.settled and not tape(bank, before)

    def panel(bank):
        result = {}
        for h in sites:
            offers = []
            for n in range(3):
                cp = grant(bank, [h] * n)
                before = counts(cp)
                status = int(mounted(cp, [ids[h]]))
                offers.append([status, tape(cp, before)])
                if status == 0:
                    break
                assert status == 8 and not offers[-1][1]
            assert offers[-1][0] == 0
            result[str(h)] = offers
        return result

    def flight(prepared, z):
        current = grant(prepared, [z])
        base = counts(current)
        used = int(current.debit.sum())
        cuts = []
        for j in range(10):
            if j:
                prior = int(current.debit.sum())
                while prior == int(current.debit.sum()) and not current.settled:
                    current.advance(limit=1)
                if prior == int(current.debit.sum()):
                    break
            assert int(current.debit.sum()) == used + j
            cuts.append(
                dict(
                    book=tape(current, base),
                    panel=panel(current),
                    credit={str(h): int(current.credit[ids[h]]) for h in sites[:12]},
                )
            )
        current.advance()
        assert current.settled
        return dict(cuts=cuts, complete=tape(current, base))

    def impacts(prepared, s, x, y, rim):
        mobile = grant(prepared, [s])
        old = int(mobile.debit.sum())
        while int(mobile.debit.sum()) < old + 2:
            assert not mobile.settled
            mobile.advance(limit=1)
        prefix = tape(mobile, counts(prepared))
        arms = {}
        for label, shooter in (("off", None), ("ring", y), ("rim", rim), ("local", x)):
            fired = grant(mobile, [] if shooter is None else [shooter])
            incident = spend(fired, shooter) if shooter in (y, rim) else {}
            price = panel(fired)
            sample = S.reserve(fired, [])
            tasks = []
            while True:
                before = counts(sample)
                status = int(mounted(sample, [ids[x]]))
                tasks.append([status, tape(sample, before)])
                if status == 8:
                    break
                assert status == 0 and len(tasks) <= 2
            count = int(fired.debit[ids[x]])
            origin = counts(fired)
            clock = int(fired.credit[ids[x]])
            while int(fired.debit[ids[x]]) == count:
                assert not fired.settled
                fired.advance(limit=1)
            outputs = tape(fired, origin)
            after = panel(fired)
            fired.advance()
            assert fired.settled
            arms[label] = dict(
                incident=incident,
                price=price,
                work=tasks,
                outputs=outputs,
                after=after,
                clock=clock,
                complete=tape(fired, origin),
            )
        return dict(prefix=prefix, arms=arms)

    rows = {}
    for i in (1, 3, 5):
        s, a, x, y = (ring[(i + k) % 6] for k in range(4))
        rs, ra = sites[i + 6], sites[6 + (i + 1) % 6]
        prev = ring[(i - 1) % 6]
        for field in (-1, 0, 1, 2):
            stock = np.zeros_like(mesh.stock)
            stock[[ids[h] for h in sites[:12]]] = 1
            stock[[ids[h] for h in (s, rs, prev, ra)]] = 0
            hand = np.zeros_like(mesh.hand)
            hand[[ids[h] for h in sites[:12]]] = orig["initial"]
            for u, v in ((a, ra), (s, rs), (x, y), (y, x)):
                hand[ids[u]] = S.chart(u).index(v)
            if field == 2:
                rx = sites[6 + (i + 2) % 6]
                hand[ids[rx]] = S.chart(rx).index(x)
            if field in (-1, 1):
                stock[[ids[x], ids[y]]] = 0
            cold = S.Settlement(
                replace(mesh, stock=stock, hand=hand, mask=np.zeros_like(mesh.mask))
            ).advance()
            if field in (-1, 1):
                author = x if field > 0 else y
                field_bank = grant(cold, [author, author])
                pulse = spend(field_bank, author)
                settled(field_bank)
            else:
                field_bank = cold
                pulse = {}
            for prep in (
                ("both", "bypass") if field == 2 else ("both", "bypass", "S", "A")
            ):
                pay_a = prep in ("both", "A")
                pay_s = prep in ("both", "S")
                grants = ([a, a] if pay_a else [ra, s]) + (
                    [s, s] if pay_s else [rs, prev]
                )
                prepared = grant(field_bank, grants)
                field_payments = []
                for payer in ([a, a] if pay_a else []) + ([s, s] if pay_s else []):
                    field_payments.append(spend(prepared, payer))
                settled(prepared)
                row = dict(
                    field=pulse,
                    grants=grants,
                    prep=field_payments,
                    quiet=panel(prepared),
                    science=flight(prepared, s),
                )
                if prep == "bypass":
                    row["localX"] = flight(prepared, x)
                if field == 2 and prep == "both":
                    row["impact"] = impacts(prepared, s, x, y, rx)
                rows[f"{i}/{field}/{prep}"] = row
    return dict(sites=sites, chart=charts, rows=rows)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use assertions. --record creates a missing archive.")
    data = acquire(4)
    assert data == acquire(6)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(
        "54 free flights, 12 impact comparisons, source preparations and work challenges agree on both collars."
    )
