"""Release a ternary-calibrated source onto the static ring during and after a paid pulse."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
STATIC = HERE.parents[1]
LAB = run_path(str(STATIC / "mass_support/remote_probe/acquire.py"))
S, SERVICE = LAB["S"], LAB["SERVICE"]
counts, delta, mounted = (SERVICE[k] for k in ("counts", "delta", "mounted"))


def run(width):
    mesh, ids, original = LAB["setup"](202, width)
    sites = original["sites"]
    ring = sites[:6]
    charts = dict(original["chart"])
    names = {i: u for u, i in ids.items()}

    def collect(bank, prior):
        entries = delta(bank, prior)
        for name in entries:
            u = int(name)
            pair = [
                list(S.chart(u)),
                [names[int(i)] for i in mesh.priority[ids[u]] if i >= 0],
            ]
            assert charts.setdefault(name, pair) == pair
        return entries

    def fund(parent, homes):
        grants = [ids[h] for h in homes]
        cp = S.reserve(parent, grants)
        S.advance_reserved(cp, grants, limit=0)
        return cp

    def bid(parent, h):
        for n in range(3):
            cp = fund(parent, [h] * n)
            before = counts(cp)
            err = mounted(cp, [ids[h]])
            if err == 0:
                return [n, collect(cp, before)]
            assert err == 8 and not collect(cp, before)
        raise AssertionError(h)

    def signed_cut(prepared, target, transfers, watchers):
        science = fund(prepared, [target])
        start = counts(prepared)
        old = int(prepared.debit.sum())
        while int(science.debit.sum()) < old + transfers:
            assert not science.settled
            science.advance(limit=1)
        assert int(science.debit.sum()) == old + transfers
        return dict(
            book=collect(science, start),
            before={str(h): bid(prepared, h) for h in watchers},
            after={str(h): bid(science, h) for h in watchers},
            clocks={
                str(h): [int(b.credit[ids[h]]) for b in (prepared, science)]
                for h in watchers
            },
        )

    base_hand = np.zeros_like(mesh.hand)
    base_hand[[ids[h] for h in sites[:12]]] = original["initial"]
    ready_stock = np.zeros_like(mesh.stock)
    ready_stock[[ids[h] for h in sites[:12]]] = 1

    def shoot(i, regime, polarity, marked):
        t, u = ring[i], ring[(i - 1) % 6]
        stock = ready_stock.copy()
        hand = base_hand.copy()
        mask = np.zeros_like(mesh.mask)
        if marked:
            mask[ids[u]] = 1
        if regime == "present":
            hand[ids[u]] = S.chart(u).index(t)
            holes = [u, t]
            grants = [u, t] if not polarity else [u if polarity > 0 else t] * 2
            actions = [] if not polarity else [grants[0]]
        else:
            other_u = [a for a in S.chart(u) if a != t]
            other_t = [a for a in S.chart(t) if a != u]
            holes = [u, t, *other_u, *other_t]
            if not polarity:
                grants, actions = holes.copy(), []
            elif polarity > 0:
                grants, actions = [u] * 4 + other_t, [u] * 3
            else:
                grants, actions = [t] * 4 + other_u, [t] * 3
        stock[[ids[h] for h in holes]] = 0
        cold = S.Settlement(replace(mesh, stock=stock, hand=hand, mask=mask)).advance()
        assert cold.settled and not counts(cold).any()
        bank = fund(cold, grants)

        def face():
            return {str(h): bid(bank, h) for h in ring}

        panels = [face()]
        field = []
        for payer in actions:
            before = counts(bank)
            assert mounted(bank, [ids[payer]]) == 0
            field.append(collect(bank, before))
            panels.append(face())
        assert np.array_equal(bank.stock, ready_stock)
        prepared = bank.hand.copy()
        prefix = counts(bank)
        start = fund(bank, [t])
        target_bid = bid(start, t)
        first = counts(start)
        while int(start.debit[ids[t]]) == int(bank.debit[ids[t]]):
            assert not start.settled
            start.advance(limit=1)
        transfer = collect(start, first)
        recipient = S.chart(t)[int(bank.hand[ids[t]])]
        probes = {str(z): bid(start, z) for z in (t, recipient)}
        start.advance()
        assert start.settled
        result = dict(
            holes=holes,
            grants=grants,
            field=field,
            panels=panels,
            admitted=target_bid,
            first=transfer,
            after=probes,
            flight=collect(start, prefix),
        )
        if regime == "present" and polarity == 1 and i == 1:
            result["three_sites"] = signed_cut(
                bank, t, 2, [sites[k] for k in (1, 0, 6)]
            )
        return result, prepared, bank

    def cycle(t, opening, check_positive):
        """Reset each capture, preserving each worker's actual next paid door."""
        hand = opening.copy()
        stock = ready_stock.copy()
        stock[ids[t]] += 1
        live = [ids[h] for h in sites[:12]]
        support = [ids[h] for h in sites]
        shots = []
        witness = None
        for n in range(770):
            if check_positive and n == 9:
                prep = S.Settlement(
                    replace(
                        mesh,
                        hand=hand.copy(),
                        stock=ready_stock,
                        mask=np.zeros_like(mesh.mask),
                    )
                ).advance()
                witness = signed_cut(prep, t, 3, [sites[k] for k in (3, 4, 5)])
            bank = S.Settlement(
                replace(
                    mesh, hand=hand.copy(), stock=stock, mask=np.zeros_like(mesh.mask)
                )
            ).advance()
            assert bank.settled
            row = {
                str(i): bank.words(k).tobytes().hex()
                for i, k in enumerate(support)
                if bank.credit[k] or bank.debit[k]
            }
            assert sum(len(v) // 2 for v in row.values()) == len(bank.tape)
            shots.append(row)
            hand[live] = bank.hand[live]
            if np.array_equal(hand[live], opening[live]):
                break
        assert len(shots) == 770 and np.array_equal(hand[live], opening[live])
        return shots, witness

    rows, cycles, fixed = {}, {}, {}
    positive_witness = None
    for i, t in enumerate(ring):
        for regime in ("present", "restored"):
            for field in (-1, 0, 1):
                key = f"{i}/{regime}/{field}"
                for ink in (0, 1):
                    row, opening, paid_bank = shoot(i, regime, field, ink)
                    rows[f"{key}/{ink}"] = row
                if regime == "present":
                    cycles[key], witness = cycle(t, opening, i == 3 and field == 1)
                    if i == 3:
                        # Use the same paid specimen as the source moves and the field stays put.
                        for j, source in enumerate(ring):
                            if j == i:
                                continue
                            first = fund(paid_bank, [source])
                            first.advance()
                            assert first.settled
                            shots, _ = cycle(source, opening, False)
                            fixed[f"{field}/{j}"] = dict(
                                science=collect(first, counts(paid_bank)), shots=shots
                            )
                    if witness is not None:
                        positive_witness = witness
    return dict(
        sites=sites,
        chart=charts,
        rows=rows,
        cycles=cycles,
        fixed=fixed,
        positive=positive_witness,
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    data = run(4)
    assert data == run(6)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("72 pulse trials and 25,410 static response launches match on both collars.")
