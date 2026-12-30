"""Pay the jobs needed for three named deliveries at each of two local shops."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
PACKET = HERE.parents[1]
LAB = run_path(str(PACKET / "acquire.py"))
S = LAB["S"]
counts, delta, mounted = (LAB[k] for k in ("counts", "delta", "mounted"))
INKS = {"plain": (0, 0, 0), "red": (1, 2, 4), "swap": (4, 1, 2)}


def shoot(width):
    mesh, ids, base = LAB["OLD"]["LAB"]["setup"](202, width)
    sites = base["sites"]
    ring = sites[:6]
    names = {i: h for h, i in ids.items()}
    charts, cases = {}, {}

    def funded(parent, who):
        gifts = [ids[h] for h in who]
        child = S.reserve(parent, gifts)
        if gifts:
            S.advance_reserved(child, gifts, limit=0)
        return child

    for priority in (0, 1):
        order = mesh.priority.copy()
        if priority:
            for u in range(len(order)):
                active = [int(z) for z in order[u] if z >= 0][::-1]
                order[u] = active + [-1] * (3 - len(active))
        chart = {}

        def books(bank, old):
            new = delta(bank, old)
            for k in new:
                h = int(k)
                roster = [list(S.chart(h)), [names[int(z)] for z in order[ids[h]] if z >= 0]]
                assert chart.setdefault(k, roster) == roster
            return new

        def shop(reserve, h, jobs):
            sales = []
            for _ in range(jobs):
                old = counts(reserve)
                attempts = []
                while True:
                    status = int(mounted(reserve, [ids[h]]))
                    changed = books(reserve, old)
                    attempts.append([status, changed])
                    if not status:
                        break
                    assert status == 8 and not changed and len(attempts) <= 2
                    S.advance_reserved(reserve, [ids[h]], limit=0)
                sales.append(attempts)
            return sales

        def next_payment(bank, expected):
            old = counts(bank)
            n = int(bank.debit.sum())
            while int(bank.debit.sum()) == n:
                assert not bank.settled
                bank.advance(limit=1)
            assert int(bank.debit.sum()) == n + 1
            new = books(bank, old)
            assert set(new) == set(map(str, expected))
            return new

        for i in (1, 3, 5):
            s, a, x, y = [ring[(i + j) % 6] for j in range(4)]
            prev = ring[(i - 1) % 6]
            rs, ra, rx = [sites[6 + (i + j) % 6] for j in range(3)]
            for ink, marks in INKS.items():
                stock = np.zeros_like(mesh.stock)
                stock[[ids[h] for h in sites[:12]]] = 1
                stock[[ids[h] for h in (s, rs, ra, prev)]] = 0
                hand = np.zeros_like(mesh.hand)
                hand[[ids[h] for h in sites[:12]]] = base["initial"]
                for u, v in ((a, ra), (s, rs), (x, y), (y, x), (rx, x)):
                    hand[ids[u]] = S.chart(u).index(v)
                mask = np.zeros_like(mesh.mask)
                for h, bit in zip((s, y, rx), marks, strict=True):
                    mask[ids[h]] = bit
                cold = S.Settlement(replace(mesh, stock=stock, hand=hand, mask=mask,
                                            priority=order)).advance()
                assert cold.settled and not counts(cold).any()
                for arm in ("packet", "local"):
                    gifts = [a, a, s, s] if arm == "packet" else [ra, s, rs, prev]
                    setup = funded(cold, gifts)
                    if arm == "packet":
                        for h in gifts:
                            assert mounted(setup, [ids[h]]) == 0
                    setup.advance()
                    assert setup.settled
                    prep = books(setup, counts(cold))

                    def inspect(bank):
                        singles = [shop(S.reserve(bank, [ids[v]] * 3), v, 3) for v in (x, y)]
                        joint = S.reserve(bank, [ids[y]] + [ids[x]] * 6)
                        S.advance_reserved(joint, [ids[y]], limit=0)
                        old = counts(joint)
                        assert mounted(joint, [ids[y]]) == 0
                        first = books(joint, old)
                        return {"clocks": [int(bank.credit[ids[v]]) for v in (x, y)],
                                "shop": singles, "jointGrant": y, "first": first,
                                "jointSales": shop(joint, x, 6)}

                    bank = funded(setup, [s if arm == "packet" else x])
                    before_launch = counts(setup)
                    approach = []
                    if arm == "packet":
                        approach = [next_payment(bank, (s, a)), next_payment(bank, (a, x))]
                    samples = {"ready": inspect(setup), "arrival": inspect(bank)}
                    outward = next_payment(bank, (x, y))
                    samples["out"] = inspect(bank)
                    local = funded(bank, [x])
                    samples["substitute"] = inspect(local)
                    assert not books(local, counts(bank))
                    # Match the substitute's one grant and the final holdings at
                    # every site. Only the genuine Y payment turns Y's door.
                    supported = funded(bank, [y])
                    cut = counts(supported)
                    assert mounted(supported, [ids[y]]) == 0
                    supported_ticket = books(supported, cut)
                    assert np.array_equal(supported.stock, local.stock)
                    samples["supported"] = inspect(supported)
                    returning = next_payment(bank, (y, x))
                    samples["return"] = inspect(bank)
                    row = dict(prepGrants=gifts, prep=prep, launch=s if arm == "packet" else x,
                               approach=approach, outward=outward, returning=returning,
                               fullPrefix=books(bank, before_launch), substituteGrant=x,
                               supportGrant=y, supportedTicket=supported_ticket,
                               samples=samples)
                    cases[f"{i}/{priority}/{ink}/{arm}"] = row
        charts[str(priority)] = chart
    return dict(sites=sites, chart=charts, cases=cases)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    a = shoot(4)
    assert a == shoot(6)
    raw = json.dumps(a, sort_keys=True, separators=(",", ":")).encode()
    dest = HERE / "books.json.gz"
    if sys.argv[1:] and not dest.exists():
        dest.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(dest.read_bytes()) == raw
    print(f"Reproduced {len(a['cases'])} local shop comparisons at both collar widths.")
