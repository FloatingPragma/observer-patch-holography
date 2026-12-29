"""Open two successive gates on a retained flight and close receiver 2181's book."""

import argparse
from collections import deque
from dataclasses import replace
import gzip
from itertools import combinations
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
TURN = HERE.parents[3] / "experiments/particle_identification/matter/spin/turn_aperture"
LAB = runpy.run_path(str(TURN / "measure.py"))
AXES = frozenset(range(6))
PAIRS = tuple(map(frozenset, combinations(AXES, 2)))
ALL = AXES
NONE = frozenset()


def name(s):
    return "".join(str(i) for i in sorted(s)) or "-"


def axis(v):
    return min(v, 11 - v)


def programs(pole):
    # Each branch is physically released from its own copy of the retained hit.
    pairs = {(ALL, b) for b in (*PAIRS, ALL, NONE)}
    pairs |= {(a, ALL) for a in (*PAIRS, ALL, NONE)}
    if pole in (0, 1, 10, 11):
        for h in AXES - {1}:
            choices = frozenset((1, h))
            for first in (choices, ALL - choices):
                for k in AXES:
                    pairs.update(
                        (first, frozenset((k, helper))) for helper in AXES - {k}
                    )
    return pairs


def acquire():
    layout = LAB["design"]()
    base = LAB["prepare"](layout["level"], stock=1)
    np = LAB["np"]
    w, clock = layout["detector"], layout["clock"]
    inputs, gates = layout["inputs"], layout["gates"]
    hands = base.hand.copy()
    # Keep spill from the clock's other two outlets out of every collection route.
    forbidden = (
        {u for route in layout["guides"][0] for u in route}
        | set(base.near[clock])
        | {w, clock}
    )
    last = layout["last"]
    parent = {last: w}
    queue = deque([last])
    while queue:
        u = queue.popleft()
        for v in map(int, base.near[u]):
            if (
                v not in parent
                and v not in forbidden
                and v != base.sink
                and base.active[v]
            ):
                parent[v] = u
                queue.append(v)
    tree = {last: w}
    for gate in gates:
        v = min(int(n) for n in base.near[gate] if n in parent)
        tree[gate] = v
        while v not in tree:
            tree[v] = parent[v]
            v = parent[v]
    direction = tree | {clock: w}
    for route in layout["guides"][0]:
        for u, v in zip(route, route[1:]):
            assert direction.setdefault(u, v) == v
    for u, v in direction.items():
        hands[u] = base.near[u].tolist().index(v)
    stock = base.stock.copy()
    stock[[*inputs, *gates, w]] = 0
    initial = LAB["Settlement"](
        replace(base, hand=hands, stock=stock, mask=base.mask * 0)
    ).advance()
    assert not (initial.credit + initial.debit).any()
    roster = {}

    def pay_from(bank, sites):
        if not sites:
            return bank
        active = LAB["reserve"](bank, sites)
        LAB["advance_reserved"](active, sites)
        assert active.settled
        return active

    def changes(start, end):
        old = start.credit + start.debit
        result = {}
        for idx in np.flatnonzero(end.credit + end.debit - old):
            u = int(idx)
            result[str(u)] = end.words(u)[int(old[u]) :].tobytes().hex()
            roster[u] = [base.near[u].tolist(), base.priority[u].tolist()]
        return result

    def classify(captured, order):
        staged = pay_from(captured, inputs)
        # Charge a pair once on each reading and pay three pilot tickets per
        # slot. Only one of the three reaches 2181. Other pilot outlets remain
        # closed. Keep 2181 passive throughout the six comparisons.
        service = runpy.run_path(
            str(HERE.parents[2] / "charge_profile/scattering/acquire.py")
        )
        all_funds = {u: 1 for u in gates} | {clock: 18}
        active = LAB["reserve"](staged, all_funds)
        depths = {}
        for u in tree:
            site = u
            depth = 0
            while site != w:
                site = tree[site]
                depth += 1
            depths[u] = depth
        visit = sorted(tree, key=depths.get, reverse=True)
        rounds = []
        for a in order:
            begin = active.credit + active.debit
            pair = [u for v, u in enumerate(gates) if axis(v) == a]
            LAB["advance_reserved"](active, pair + [clock] * 3, limit=0)
            for u in visit:
                status = service["mounted"](active, u)
                assert status in (0, 8)
            service["pay"](active, clock, 3)
            tape = {}
            for idx in np.flatnonzero(active.credit + active.debit - begin):
                u = int(idx)
                tape[str(u)] = active.words(u)[int(begin[u]) :].tobytes().hex()
                roster[u] = [base.near[u].tolist(), base.priority[u].tolist()]
            rounds.append(tape)
        return dict(release=changes(captured, staged), rounds=rounds)

    cases = {}
    for pole in (-1, *range(12)):
        captured = pay_from(initial, [] if pole < 0 else [layout["sources"][pole]])
        first_book = changes(initial, captured)
        panels = {}
        pairs = programs(pole)
        for first in sorted({a for a, b in pairs}, key=name):
            kept = pay_from(
                captured, [u for v, u in enumerate(inputs) if axis(v) in first]
            )
            follow = {}
            for second in sorted({b for a, b in pairs if a == first}, key=name):
                caught = pay_from(
                    kept, [u for v, u in enumerate(gates) if axis(v) in second]
                )
                final = LAB["reserve"](caught, [clock])
                LAB["advance_reserved"](final, [clock], limit=0)
                while not final.debit[clock]:
                    final.advance(limit=1)
                follow[name(second)] = dict(
                    release=changes(kept, caught), close=changes(caught, final)
                )
            panels[name(first)] = dict(release=changes(captured, kept), later=follow)
        cases[str(pole)] = dict(
            capture=first_book,
            settings=panels,
            scan=[classify(captured, o) for o in (range(6), range(5, -1, -1))],
        )
    return dict(
        design={
            k: layout[k]
            for k in (
                "level",
                "detector",
                "clock",
                "last",
                "sources",
                "inputs",
                "gates",
            )
        },
        roster=roster,
        cases=cases,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions.")
    raw = json.dumps(acquire(), separators=(",", ":"), sort_keys=True).encode()
    path = HERE / "continuing.json.gz"
    if args.record:
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(
        "Reproduced both gates and every final detector window on the continuing flights."
    )
