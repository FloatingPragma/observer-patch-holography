"""Commission two passive relays and release one surplus to ordinary repair."""

from dataclasses import replace
from itertools import combinations, product
from pathlib import Path
from runpy import run_path
import gzip
import json
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE.parent / "oblique/acquire.py"))
S, PAY, MASKS = (BASE[k] for k in ("S", "PAY", "MASKS"))
PAIRS = tuple(a | b for a, b in combinations((1, 2, 4, 8), 2))


def experiment(mount, mask, pair, first, second, mode, *, source_inks=(1, 2, 4, 8)):
    mesh, ids, names, start, ring, layout = mount.args
    source, motor = ring[0], ring[6]
    plates = [ring[4], ring[1]]
    inlets = [ring[10], ring[7]]
    routes = [[ids[u] for u in a] for a, _ in layout["routes"]]
    parents = BASE["tree"](routes)
    roots = [p[0] for p in routes]
    ref, catch = [ids[u] for u in layout["routes"][0][1][-2:]]
    witness = ids[layout["witness"]]
    hand = start.copy()
    stock = np.zeros_like(mesh.stock)
    ink = np.zeros_like(mesh.mask)

    def point(u, v):
        hand[u] = mesh.near[u].tolist().index(v)

    stock[ring[:12]] = 1
    stock[plates] = 0
    stock[source] = int(mode != "dark")
    stock[[ref, *roots]] = 1
    for i, u in enumerate(roots):
        ink[u] = mask & source_inks[i]
    for parent, children in parents.items():
        stock[parent] = 2 - len(children)
        for child in children:
            point(child, parent)
    point(motor, source)
    point(ref, catch)
    point(catch, witness)
    ink[ref] = pair
    targets = plates.copy()
    if mode == "closed":
        disallowed = set(ring) | set(roots) | set(parents) | {ref, catch, witness}
        alternatives = ([ids[v] for v in path] for _, path in layout["routes"])
        side, out = next(
            (u, v)
            for path in alternatives
            for u, v in zip(path, path[1:])
            if u not in disallowed and v not in disallowed
        )
        inlets[0], targets[0] = side, out
        stock[side] = 1
    for inlet, target, mark in zip(inlets, targets, (first, second), strict=True):
        ink[inlet] = mark
        point(inlet, target)
    stock[catch] = 0
    opening = S.Settlement(replace(mesh, stock=stock, hand=hand, mask=ink)).advance()
    assert not len(opening.tape)
    bank = S.reserve(opening, [*roots, *inlets, ref])
    order = []

    def issue(u):
        row = PAY(bank, u)
        assert row is not None
        v = int(mesh.near[u, row[2] & 7])
        assert int(mesh.priority[v, (row[3] & 7) - 3]) == u
        order.append([names[u], names[v]])
        return v

    def feed(u):
        for child in sorted(parents.get(u, ())):
            feed(child)
            assert issue(child) == u

    S.advance_reserved(bank, [*inlets, ref, *roots], limit=0)
    for inlet in inlets:
        issue(inlet)
    assert issue(ref) == catch
    feed(motor)
    assert int(bank.stock[motor]) == 2 and int(bank.mask[motor]) == mask
    assert np.count_nonzero(bank.stock[: mesh.sink] > 1) == 1

    def words(bank):
        return {
            str(names[int(i)]): bank.words(int(i)).tobytes().hex()
            for i in np.flatnonzero(bank.credit + bank.debit)
        }

    def pages(u):
        return [
            [k, int(stamp) >> 32, names[(int(stamp) & 0xFFFFFFFF) - 1]]
            for k, stamp in enumerate(bank.page[u])
            if stamp
        ]

    ready = words(bank)
    bank.advance()
    assert bank.settled
    paid = words(bank)
    before = [pages(catch), pages(witness)]
    fork = S.reserve(bank, [witness, witness])
    price = 0
    while (row := PAY(fork, witness)) is None:
        S.advance_reserved(fork, [witness], limit=0)
        price += 1
        assert price <= 2
    v = int(mesh.near[witness, row[2] & 7])
    assert int(mesh.priority[v, (row[3] & 7) - 3]) == witness
    watched = {int(k) for k in paid} | {names[v], names[witness], names[catch]}
    chart = {
        str(u): [
            [names.get(int(v)) for v in r]
            for r in (mesh.near[ids[u]], mesh.priority[ids[u]])
        ]
        for u in watched
    }
    endpoints = [catch, witness]
    if mode == "open":
        science_word = int(bank.words(catch)[1])
        endpoints.insert(0, int(mesh.priority[catch, (science_word & 7) - 3]))
    return dict(
        arriving_pages=pages(endpoints[0]) if mode == "open" else [],
        clocks=[bank.known[u].tolist() for u in endpoints],
        ready=ready,
        prep=order,
        books=paid,
        pages=before,
        job=[price, names[v], *row[2:]],
    ), chart


def campaign():
    layouts = json.loads((HERE.parent / "layouts.json").read_text())
    result = {}
    for key, layout in layouts.items():
        mount = BASE["mounting"](*map(int, key.split("/")), layout)
        chart, arms = {}, {}
        for s, f, a, b in product(MASKS, PAIRS, (0, 1, 2), (0, 1, 2)):
            modes = ("open", "closed", "dark") if (a, b) == (1, 2) else ("open",)
            for mode in modes:
                run, local = experiment(mount, s, f, a, b, mode)
                for k, doors in local.items():
                    assert chart.setdefault(k, doors) == doors
                arms[f"{s}/{f}/{a}/{b}/{mode}"] = run
        result[key] = dict(arms=arms, chart=chart)
    return result


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions; --record creates a missing archive.")
    raw = json.dumps(campaign(), sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as output:
            output.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("Reproduced 2,112 paid preparations and passive-flight exposures.")
