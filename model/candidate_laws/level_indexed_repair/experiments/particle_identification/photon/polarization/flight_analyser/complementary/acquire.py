"""Deliver one of six actual two-mark reference payments after the signal leaves."""

from dataclasses import replace
from itertools import combinations
from pathlib import Path
from runpy import run_path
import gzip
import json
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE.parent / "acquire.py"))
S, PAY, SMALL, API, STATIC = (BASE[k] for k in ("S", "PAY", "SMALL", "API", "STATIC"))
PAIRS = tuple(combinations(range(4), 2))


def merge(left, right):
    return next(u for u in left if u in right)


def trial(mesh, names, ring, layout, start, x, pair, lit):
    origins = [left[0] for left, _ in layout["routes"]]
    left, right = zip(*layout["routes"])
    motor, catch = left[0][-1], right[0][-1]
    source, witness = ring[0], layout["witness"]
    joins = {merge(right[a], right[b]) for a, b in PAIRS}
    stocked = {u for path in (*left, *right) for u in path} | set(ring[:12])
    assert joins <= stocked and catch not in joins and not joins.intersection(ring[:12])
    hands = start.copy()
    stock = np.zeros_like(mesh.stock)
    stock[list(stocked)] = 1
    stock[[motor, catch, *joins]] = 0
    labels = np.zeros_like(mesh.mask)
    labels[origins] = [1, 2, 4, 8]
    labels[witness] = 16

    def door(u, v):
        return mesh.near[u].tolist().index(v)

    doors = {}
    for s, r in zip(left, right):
        assert s[0] == r[0] and s[-1] == motor and r[-1] == catch
        for path in (s, r):
            for u, v in zip(path[1:], path[2:]):
                assert doors.setdefault(u, v) == v
                hands[u] = door(u, v)
        assert (door(s[0], s[1]) + 1) % 3 == door(r[0], r[1])
        hands[r[0]] = door(r[0], r[1])
    hands[origins[x]] = door(origins[x], left[x][1])
    hands[catch] = door(catch, witness)
    opening = S.Settlement(
        replace(mesh, stock=stock, mask=labels, hand=hands)
    ).advance()
    assert not len(opening.tape)
    power = 36
    bank = S.reserve(
        opening,
        [origins[x], *origins, *sorted(joins), source, *([motor] * (power + 1))],
    )

    def fund(b, homes):
        S.advance_reserved(b, homes, limit=0)

    def pay(b, u):
        row = PAY(b, u)
        if row is None:
            return None
        v = int(mesh.near[u, row[2] & 7])
        assert (
            row[2] >> 3 == row[3] >> 3 and int(mesh.priority[v, (row[3] & 7) - 3]) == u
        )
        return [names[u], names[v], *row[2:]]

    def deliver(path):
        rows = []
        for u, v in zip(path, path[1:]):
            row = pay(bank, u)
            assert row is not None and row[1] == names[v]
            rows.append(row)
        return rows

    def books():
        out = {
            str(names[u]): bank.words(u).tobytes().hex()
            for u in stocked | set(ring) | {witness}
            if bank.credit[u] + bank.debit[u]
        }
        assert sum(len(b) // 2 for b in out.values()) == int(
            bank.credit.sum() + bank.debit.sum()
        )
        return out

    def gates():
        rows = []
        for u in ring[:6]:
            fork = S.reserve(bank, [u] * 3)
            job = []
            cost = 0
            for _ in range(3):
                while (row := pay(fork, u)) is None:
                    fund(fork, [u])
                    cost += 1
                job.append([cost, *row])
            rows.append(job)
        return rows

    def local(u):
        pages = [
            [i, int(n) >> 32, names[(int(n) & 0xFFFFFFFF) - 1]]
            for i, n in enumerate(bank.page[u])
            if n
        ]
        return [
            bank.words(u).tobytes().hex(),
            int(bank.stock[u]),
            int(bank.hand[u]),
            int(bank.mask[u]),
            bank.known[u].tolist(),
            pages,
        ]

    fund(bank, [origins[x]])
    entry = deliver(left[x])
    assert bank.stock[motor] == 1 and bank.mask[motor] == 1 << x
    fund(bank, [motor] * power)
    turns, dates, retires, surveys = [], [], [], {}
    reference = None
    for _ in range(100):
        old_motor, old_source = int(bank.debit[motor]), int(bank.debit[source])
        bank.advance(limit=1)
        if bank.debit[motor] != old_motor:
            assert bank.debit[motor] == old_motor + 3
            turns.append([int(bank.credit[source]), int(bank.debit[source])])
            for v in mesh.near[motor]:
                assert bank.stock[v] >= 1
                retires.append(
                    [
                        names[int(v)],
                        int(bank.credit[v]),
                        int(bank.debit[v]),
                        int(bank.stock[v]),
                        int(bank.stock[mesh.sink]),
                    ]
                )
                bank.stock[v] -= 1
                bank.stock[mesh.sink] += 1
            if len(turns) == 1 and lit:
                fund(bank, [source])
        if bank.debit[source] != old_source:
            assert bank.debit[source] == old_source + 1
            dates.append(len(turns))
        if reference is None and (dates or (not lit and len(turns) == 2)):
            before = books()
            a, b = pair
            j = merge(right[a], right[b])
            spare = sorted(joins - {j})
            fund(bank, spare)
            before_joins = {str(names[v]): int(bank.stock[v]) for v in joins}
            branch = []
            for k in pair:
                fund(bank, [origins[k]])
                route = right[k]
                branch.append(deliver(route[: route.index(j) + 1]))
            joined = local(j)
            assert joined[1] == 2 and joined[3] == (1 << a) | (1 << b)
            trunk = deliver(right[a][right[a].index(j) :])
            assert (
                bank.stock[j] == 1
                and int(bank.mask[catch]) == int(bank.mask[j])
                and bank.stock[catch] == 1
            )
            reference = dict(
                branches=branch,
                fill=[names[v] for v in spare],
                before=before_joins,
                junction=names[j],
                joined=joined,
                trunk=trunk,
                ready=[local(catch), local(witness)],
            )
        returns = int(bank.credit[source]) - len(turns)
        if (
            lit
            and turns
            and returns == bank.debit[source]
            and returns in (0, 1)
            and str(returns) not in surveys
        ):
            surveys[str(returns)] = gates()
        if bank.credit[witness] or (not lit and len(turns) == power // 3):
            break
    else:
        raise AssertionError("Unfinished references or science")
    assert reference is not None and pay(bank, catch) is None
    return dict(
        source=entry,
        beforeChoice=before,
        reference=reference,
        books=books(),
        turns=turns,
        dates=dates,
        retires=retires,
        prices=surveys,
        closed=[local(catch), local(witness)],
    )


def campaign(level, shot, settings):
    raw = json.loads(
        gzip.decompress(
            (STATIC / ("small.json.gz" if level == 1 else "books.json.gz")).read_bytes()
        )
    )
    if level == 1:
        mesh = SMALL["prepare"](1, placement=1, stock=1)
        ids = {u: u for u in range(mesh.sink)}
    else:
        mesh, ids, _ = API["LAB"]["apparatus"](8)
    names = {int(v): int(k) for k, v in ids.items()}
    listed = (
        {u for pair in settings["routes"] for path in pair for u in path}
        | set(raw["sites"])
        | {settings["witness"]}
    )
    chart = {
        str(u): [
            [names.get(int(v)) for v in row]
            for row in (mesh.near[ids[u]], mesh.priority[ids[u]])
        ]
        for u in listed
    }
    layout = dict(
        routes=[
            [[ids[u] for u in path] for path in pair] for pair in settings["routes"]
        ],
        witness=ids[settings["witness"]],
    )
    ring = [ids[u] for u in raw["sites"]]
    hands = np.zeros_like(mesh.hand)
    hands[ring[:12]] = raw["initial"]
    for original in raw["groups"]["far/0"][:shot]:
        for i, data in original.items():
            u = ring[int(i)]
            hands[u] = (int(hands[u]) + sum(b < 3 for b in bytes.fromhex(data))) % 3
    arms = {}
    for a, b in PAIRS:
        for x, lit in [*((x, True) for x in range(4)), (a, False)]:
            key = f"{x}/{a}{b}/" + ("on" if lit else "off")
            arms[key] = trial(mesh, names, ring, layout, hands, x, (a, b), lit)
    return dict(chart=chart, arms=arms)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions; --record creates a missing archive.")
    physical = json.loads((HERE / "layouts.json").read_text())
    snapshots = {k: campaign(*map(int, k.split("/")), v) for k, v in physical.items()}
    result = json.dumps(snapshots, separators=(",", ":"), sort_keys=True).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as stream:
            stream.write(gzip.compress(result, mtime=0))
    assert gzip.decompress(path.read_bytes()) == result
    print(
        "Replayed the complete 4-source, 6-reference tables and blanks on both flights and mountings."
    )
