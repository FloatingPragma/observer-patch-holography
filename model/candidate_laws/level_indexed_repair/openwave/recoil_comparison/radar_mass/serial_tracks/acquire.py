"""Mount four paid local reversals at two repeatedly visited registers."""

import argparse
from collections import deque
from dataclasses import replace
import gzip
from itertools import pairwise, permutations
import json
from pathlib import Path
from random import Random
import runpy

HERE = Path(__file__).resolve().parent
TRACKS = HERE.parent.parent / "port_tracks"
native = runpy.run_path(str(TRACKS / "acquire.py"))
prepare, Settlement, funded = (native[k] for k in ("prepare", "Settlement", "funded"))
SEED = 6287


def connector(rows, start, end, occupied):
    parents = {start: None}
    queue = deque([start])
    while queue:
        u = queue.popleft()
        if u == end:
            reverse = []
            while u is not None:
                reverse.append(u)
                u = parents[u]
            return reverse[::-1]
        for v in rows[u]:
            if v in rows and v not in parents and (v == end or v not in occupied):
                parents[v] = u
                queue.append(v)
    return []


def design(base):
    rows = {
        u: tuple(map(int, row))
        for u, row in enumerate(base.near)
        if base.active[u] and base.sink not in row
    }

    def bend(target, approach):
        sides = rows[approach]
        j = sides.index(target)
        return [sides[(j - 1) % 3], approach, target, approach, sides[(j + 1) % 3]]

    choices = []
    for target, sides in rows.items():
        for i in range(3):
            x, y = sides[i], sides[(i + 1) % 3]
            if x not in rows or y not in rows:
                continue
            bends = [bend(target, x), bend(target, y)]
            used = set(bends[0]) | set(bends[1])
            if len(used) == 7 and used <= rows.keys():
                choices.append((bends, used))
    if len(choices) < 2:
        return None
    rng = Random(SEED)
    for _ in range(min(2500, len(choices) ** 2)):
        (a, ua), (b, ub) = rng.sample(choices, 2)
        if ua & ub:
            continue
        pieces = [a[0], b[0], a[1], b[1]]
        for order in permutations(range(3)):
            used = ua | ub
            links = {}
            for i in order:
                link = connector(rows, pieces[i][-1], pieces[i + 1][0], used)
                if not link:
                    break
                links[i] = link
                used.update(link)
            if len(links) != 3:
                continue
            terminal = pieces[-1][-1]
            witness = next(
                (v for v in rows[terminal] if v in rows and v not in used), None
            )
            if witness is None:
                continue
            route = pieces[0].copy()
            for i in range(3):
                route.extend(links[i][1:-1])
                route.extend(pieces[i + 1])
            return dict(
                route=route, A=a[0][2], B=b[0][2], stop=pieces[2][-1], witness=witness
            )
    return None


def mount():
    for level in range(4):
        base = prepare(level, seed=SEED, placement=1, stock=1)
        layout = design(base)
        if layout:
            return level, layout
    raise ValueError("No layout in the enrolled search")


def echo_pair(bank, targets):
    """Two separate continuations, each stopped just after its second paid contact."""
    result = {}
    initial = bank.credit + bank.debit
    initial_credits = int(bank.credit.sum())
    for caller in targets:
        child = native["reserve"](bank, {caller: 1})
        native["advance_reserved"](child, {caller: 1}, limit=0)
        while int(child.credit.sum()) < initial_credits + 2:
            child.advance(limit=1)
            if child.settled and int(child.credit.sum()) < initial_credits + 2:
                raise ValueError(
                    "Two paid transfers were not available on this control"
                )
        assert int(child.credit.sum()) == initial_credits + 2
        result[str(caller)] = {
            str(u): child.words(u)[initial[u] :].tobytes().hex()
            for u in range(child.a.sink)
            if child.credit[u] + child.debit[u] != initial[u]
        }
    return result


def shots(base, layout, echoes=False):
    route, witness = layout["route"], layout["witness"]
    end = route[-1]
    hands = base.hand.copy()
    last_hand = {}
    for u, v in pairwise(route + [witness]):
        side = list(base.near[u]).index(v)
        if u in last_hand:
            assert side == (last_hand[u] + 1) % 3
        else:
            hands[u] = side
        last_hand[u] = side
    books, roster = {}, {}
    for mode in ("whole", "dark", "direct", "interrupted"):
        stock = base.stock.copy()
        stock[witness] = stock[end] = 0
        if mode == "interrupted":
            stock[layout["stop"]] = 0
        cold = Settlement(replace(base, stock=stock, hand=hands)).advance()
        assert cold.settled and not (cold.credit + cold.debit).any()
        source = (
            {} if mode == "dark" else {end: 1} if mode == "direct" else {route[0]: 1}
        )
        arrived, tape = funded(cold, source, roster)

        def tasks(bank):
            return {
                str(i): funded(bank, {end: i} if i else {}, roster)[1] for i in (0, 1)
            }

        record = dict(
            flight=tape, tasks=tasks(arrived), openingResidents=int(stock.sum())
        )
        if mode == "interrupted":
            fixed, finish = funded(arrived, {layout["stop"]: 1}, roster)
            record.update(finish=finish, resumedTasks=tasks(fixed))
        if echoes:
            questions = echo_pair(arrived, (layout["A"], layout["B"]))
            if mode == "interrupted":
                questions["resumed"] = echo_pair(fixed, (layout["A"], layout["B"]))
            books[mode] = questions
        else:
            books[mode] = record
    return dict(books=books, roster=roster)


def acquire(echoes=False):
    level, layout = mount()
    modes = {}
    for reversed_priority in (False, True):
        base = prepare(
            level, seed=SEED, placement=1, stock=1, reverse_priority=reversed_priority
        )
        modes["reversed" if reversed_priority else "standard"] = shots(
            base, layout, echoes
        )
    return dict(level=level, working=int(base.active.sum()), layout=layout, modes=modes)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    cli.add_argument("--echoes", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        cli.error("Verification requires assertions")
    data = acquire(args.echoes)
    encoded = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / ("echoes.json.gz" if args.echoes else "books.json.gz")
    if args.record:
        with path.open("xb") as fp:
            fp.write(gzip.compress(encoded, mtime=0))
    assert gzip.decompress(path.read_bytes()) == encoded
    print(data["level"], data["layout"])
