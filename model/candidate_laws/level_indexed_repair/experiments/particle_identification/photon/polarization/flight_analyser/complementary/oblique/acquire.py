"""Merge selected origin payments before the established single-grant flight."""

from collections import defaultdict
from dataclasses import replace
from functools import partial
from itertools import combinations
from pathlib import Path
from runpy import run_path
import gzip
import json
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
OLD = run_path(str(HERE.parent / "acquire.py"))
S, PAY = OLD["S"], OLD["PAY"]
MASKS = (1, 2, 4, 8, 14, 13, 11, 7)


def tree(paths):
    """Converging native doors, with each shared edge paid once."""
    children = defaultdict(set)
    for path in paths:
        for child, parent in zip(path, path[1:]):
            children[parent].add(child)
    return children


def trial(mesh, ids, names, initial, ring, layout, signal, ref, lit):
    routes = [[[ids[u] for u in p] for p in both] for both in layout["routes"]]
    left, right = zip(*routes)
    origins = [p[0] for p in left]
    motor, catcher = left[0][-1], right[0][-1]
    witness = ids[layout["witness"]]
    source = ring[0]
    selected = [p for i, p in enumerate(left) if signal & (1 << i)]
    references = [p for i, p in enumerate(right) if ref & (1 << i)]
    used = {u for pair in routes for p in pair for u in p} | set(ring[:12])
    st = np.zeros_like(mesh.stock)
    st[list(used)] = 1
    st[[motor, catcher]] = 0
    lab = np.zeros_like(mesh.mask)
    lab[origins] = [1, 2, 4, 8]
    lab[witness] = 16
    hands = initial.copy()

    def point(u, v):
        hands[u] = mesh.near[u].tolist().index(v)

    # Every possible reference fork starts empty. Independent of the later filter.
    all_right = tree(right)
    forks = {
        u for u, children in all_right.items() if u != catcher and len(children) > 1
    }
    st[list(forks)] = 0
    for u, children in tree(selected).items():
        if u != motor:
            assert 1 <= len(children) <= 2
            st[u] = 2 - len(children)
    for a, b in routes:
        for path in (a, b):
            for u, v in zip(path[1:], path[2:]):
                point(u, v)
        if a in selected:
            point(a[0], a[1])
            assert (hands[a[0]] + 1) % 3 == mesh.near[b[0]].tolist().index(b[1])
        else:
            point(b[0], b[1])
    point(catcher, witness)
    opening = S.Settlement(replace(mesh, stock=st, mask=lab, hand=hands)).advance()
    assert not len(opening.tape)
    bank = S.reserve(
        opening, [*origins, *origins, *sorted(forks), source, *([motor] * 38)]
    )

    def fund(sites):
        S.advance_reserved(bank, sites, limit=0)

    def books():
        rows = {
            str(names[u]): bank.words(u).tobytes().hex()
            for u in used | set(ring) | {witness}
            if bank.debit[u] + bank.credit[u]
        }
        assert sum(len(v) // 2 for v in rows.values()) == int(
            bank.debit.sum() + bank.credit.sum()
        )
        return rows

    def send(paths):
        kids = tree(paths)
        finish = paths[0][-1]
        fund([p[0] for p in paths])

        origin_rank = {
            u: min(i for i, path in enumerate(paths) if u in path) for u in kids
        }
        origin_rank.update({p[0]: i for i, p in enumerate(paths)})

        def forward(parent):
            for u in sorted(kids.get(parent, ()), key=origin_rank.__getitem__):
                forward(u)
                row = PAY(bank, u)
                assert row is not None
                assert int(mesh.near[u, row[2] & 7]) == parent
                assert int(mesh.priority[parent, (row[3] & 7) - 3]) == u
                assert row[2] >> 3 == row[3] >> 3

        forward(finish)

    send(selected)
    assert int(bank.mask[motor]) == signal and 1 <= bank.stock[motor] <= 3
    fund([motor] * (37 - int(bank.stock[motor])))
    dates, turns, retired = [], 0, []
    before = ready = None
    for _ in range(100):
        old_motor, old_source = int(bank.debit[motor]), int(bank.debit[source])
        bank.advance(limit=1)
        if bank.debit[motor] != old_motor:
            assert bank.debit[motor] == old_motor + 3
            turns += 1
            for v in mesh.near[motor]:
                assert bank.stock[v] >= 1
                retired.append([names[int(v)], int(bank.credit[v]), int(bank.debit[v])])
                bank.stock[v] -= 1
                bank.stock[mesh.sink] += 1
            if turns == 1 and lit:
                fund([source])
        if bank.debit[source] != old_source:
            dates.append(turns)
        if ready is None and (dates or (not lit and turns == 2)):
            before = books()
            chosen = tree(references)
            fund(sorted(u for u in forks if len(chosen.get(u, ())) < 2))
            send(references)
            assert bank.stock[catcher] == 1 and int(bank.mask[catcher]) == ref
            ready = [
                int(bank.stock[catcher]),
                int(bank.hand[catcher]),
                bank.words(catcher).tobytes().hex(),
            ]
        if bank.credit[witness] or (not lit and turns == 12):
            break
    else:
        raise AssertionError("The instrument did not finish its flight.")
    assert dates == ([1, 4] if lit else []) and PAY(bank, catcher) is None
    return dict(before=before, ready=ready, books=books(), retired=retired)


def mounting(level, shot, layout, *, width=8):
    filename = "small.json.gz" if level == 1 else "books.json.gz"
    raw = json.loads(gzip.decompress((OLD["STATIC"] / filename).read_bytes()))
    if level == 1:
        mesh = OLD["SMALL"]["prepare"](1, placement=1, stock=1)
        ids = {u: u for u in range(mesh.sink)}
    else:
        mesh, ids, _ = OLD["API"]["LAB"]["apparatus"](width)
    names = {int(v): int(k) for k, v in ids.items()}
    ring = [ids[k] for k in raw["sites"]]
    hands = np.zeros_like(mesh.hand)
    hands[ring[:12]] = raw["initial"]
    for prior in raw["groups"]["far/0"][:shot]:
        for i, words in prior.items():
            u = ring[int(i)]
            hands[u] = (int(hands[u]) + sum(b < 3 for b in bytes.fromhex(words))) % 3
    return partial(trial, mesh, ids, names, hands, ring, layout)


def campaign(shoot):
    runs = {}
    for s in MASKS:
        for a, b in combinations(range(4), 2):
            ref = (1 << a) | (1 << b)
            for lit in (True, False):
                runs[f"{s}/{ref}/{int(lit)}"] = shoot(s, ref, lit)
    return runs


def select(word, command):
    # The firmware reads only the catcher's second incoming word.
    if word is None:
        return None
    if command == "half":
        wheel = (1, 7, 13, 4, 8, 14, 11, 2)
        return wheel[(wheel.index(word >> 3) + 1) % len(wheel)]
    pi = (4, 1, 8, 2) if command == "cycle" else (2, 8, 1, 4)
    m = sum(out for j, out in enumerate(pi) if (word >> 3) & (1 << j))
    return m if command == "cycle" else 15 ^ m


def run_commands(shoot, other_shot, catch, next_catch, first_books, second_books):
    notes, square = {}, {}
    for s in MASKS:
        prefix = shoot(s, 3, True)
        assert prefix == first_books[f"{s}/3/1"]
        incoming = [b for b in bytes.fromhex(prefix["books"][str(catch)]) if b & 7 >= 3]
        assert len(incoming) == 2
        for command in ("cycle", "complement", "half"):
            send = select(incoming[1], command)
            for a, b in combinations(range(4), 2):
                ref = (1 << a) | (1 << b)
                second = other_shot(send, ref, True)
                assert second == second_books[f"{send}/{ref}/1"]
                notes[f"{s}/{command}/{ref}"] = [catch, 2, incoming[1], send]
                if command == "half":
                    got = [
                        b
                        for b in bytes.fromhex(second["books"][str(next_catch)])
                        if b & 7 >= 3
                    ]
                    assert len(got) == 2
                    repeat = select(got[1], command)
                    third = shoot(repeat, ref, True)
                    assert third == first_books[f"{repeat}/{ref}/1"]
                    square[f"{s}/{ref}"] = [next_catch, 2, got[1], repeat]
        blank = shoot(s, 3, False)
        assert blank == first_books[f"{s}/3/0"]
        inc = [b for b in bytes.fromhex(blank["books"][str(catch)]) if b & 7 >= 3]
        assert len(inc) == 1
        for command in ("cycle", "complement", "half"):
            assert select(None, command) is None
    return notes, square


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Keep assertions on; --record creates a missing archive.")
    layouts = json.loads((HERE.parent / "layouts.json").read_text())
    mounts = {
        k: mounting(*map(int, k.split("/")), setup) for k, setup in layouts.items()
    }
    exposures = {k: campaign(shoot) for k, shoot in mounts.items()}
    commands, doubles = {}, {}
    for key, setup in layouts.items():
        level, shot = key.split("/")
        next_key = level + ("/22" if shot == "152" else "/152")
        catch = setup["routes"][0][1][-1]
        commands[key], doubles[key] = run_commands(
            mounts[key],
            mounts[next_key],
            catch,
            layouts[next_key]["routes"][0][1][-1],
            exposures[key],
            exposures[next_key],
        )
    result = dict(flights=exposures, commands=commands, doubled=doubles)
    data = json.dumps(result, sort_keys=True, separators=(",", ":")).encode()
    output = HERE / "books.json.gz"
    if sys.argv[1:] and not output.exists():
        with output.open("xb") as f:
            f.write(gzip.compress(data, mtime=0))
    assert gzip.decompress(output.read_bytes()) == data
    print(
        "Reacquired 384 single-stage books and all 576 single- and 192 double-command comparisons."
    )
