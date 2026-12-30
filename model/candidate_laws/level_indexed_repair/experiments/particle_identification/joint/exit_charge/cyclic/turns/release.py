"""Stopped groups and late receivers. The acquisition uses no representation table."""

import ctypes
from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "acquire.py"))
from engine import FIELDS, Settlement, View, native  # noqa: E402

PLAN = (HERE / "RELEASE_PLAN.md").read_text(encoding="utf-8")
ROWS = [line.strip("| ").split(" | ") for line in PLAN.splitlines()
        if line.startswith("| ") and line[2].isdigit()]
OPEN, MATCH = ROWS[:8], ROWS[8:]
assert len(OPEN) == len(MATCH) == 8
TOUR = [""] + PLAN.split("```text\n")[1].splitlines()[0].split()
GROUPS = {"U": ("5", "00145"), "V": ("04", "2234")}


def prepare(width, depth):
    mesh, names, ring, rim, _ = LAB["mount"](width)
    closed = set(ring + rim)

    def extend(path):
        near = set(map(int, mesh.near[path[-1]]))
        for v in sorted(near - closed - set(path) - {mesh.sink}):
            if len(path) <= depth:
                yield from extend(path + [v])
            else:
                extra = set(map(int, mesh.near[v]))
                if not extra.intersection(closed | set(path[:-1]) | {mesh.sink}):
                    yield path + [v]

    def disjoint(keys, used):
        if not keys:
            yield {}
            return
        i = keys[0]
        for path in extend([rim[i]]):
            support = set(path) | set(mesh.near[path[-1]])
            if not used.intersection(support):
                for rest in disjoint(keys[1:], used | support):
                    yield {i: path, **rest}

    arms = next(disjoint([0, 1, 2, 4, 5], set()))
    hand, stock = mesh.hand.copy(), np.zeros_like(mesh.stock)
    stock[ring] = 1
    for path in arms.values():
        for u, v in zip(path[:-2], path[1:-1], strict=True):
            hand[u] = list(mesh.near[u]).index(v)
    mesh = replace(mesh, hand=hand, stock=stock)
    sites = closed | {v for path in arms.values() for v in path}
    sites.update(int(v) for path in arms.values() for v in mesh.near[path[-1]])
    roster = {}
    for u in sites:
        out = [names.get(v) for v in mesh.near[u]]
        priority = [names.get(v) for v in mesh.priority[u]]
        roster[names[u]] = [out, priority, int(mesh.hand[u])]
    geometry = dict(ring=[names[j] for j in ring], rim=[names[j] for j in rim],
                    arms={j: [names[x] for x in path] for j, path in arms.items()},
                    roster=roster)
    return mesh, names, ring, rim, arms, geometry


def record(width, depth):
    mesh, names, ring, rim, arms, result = prepare(width, depth)
    cases = {}
    service = native().advance

    def shot(header, commands, mode, fixed=None):
        bank = Settlement(mesh).advance()
        assert bank.settled and not (bank.debit + bank.credit).any()
        capacity = np.full(mesh.sink+1, 128, dtype=np.int64)
        capacity[ring+rim] = 16384
        bank.start = np.r_[np.int64(0), capacity.cumsum()]
        bank.tape = np.zeros(int(bank.start[-1]), dtype=np.uint8)
        bank.front = np.zeros((2, 16384), dtype=np.int64)
        view = View(*(getattr(bank, k).ctypes.data for k in FIELDS))
        paid, withdrawn = 0, 0

        def grant(u, amount=1):
            nonlocal paid
            bank.stock[u] += amount
            paid += amount
            bank.progress[1] = 0
            error = service(ctypes.byref(view), mesh.sink, mesh.bea, bank.front.shape[1],
                            int(width == 5), -1)
            assert not error and bank.settled

        def ask(digits):
            nonlocal withdrawn
            for i in digits:
                grant(ring[int(i)])
                assert bank.stock[rim].sum() == 1
                bank.stock[rim] = 0
                withdrawn += 1

        def outward(i):
            u = ring[i]
            last = next(int(t) for t in reversed(bank.words(u)) if t < 3)
            return mesh.near[u, last] == rim[i]

        ask(header)
        assert all(outward(i) for i in (0, 1, 3))
        rounds, grants = [], ""
        if fixed is None:
            for c in commands:
                for digits in GROUPS[c]:
                    for n in range(1, 41):
                        ask(digits)
                        if all(outward(i) for i in (0, 1, 3)):
                            break
                    else:
                        raise AssertionError("No stopping receipt")
                    rounds.append(n)
                    grants += digits*n
        else:
            ask(fixed)

        # Only now install the relays. No old receipt or phase enters a receiver.
        survey = mode == "survey"
        active = (0, 1, 2, 4) if survey else (1, 2, 4, 5)
        parked = [rim[i] for i in range(6) if i not in active]
        residents = []
        for i in active:
            path = arms[i]
            assert not bank.credit[path[1:]].any()
            residents.extend(path[:-3] if mode == "empty" else path[:-2])
            parked.append(path[-2])
            if survey:
                residents.append(path[-1])
                parked.extend(int(v) for v in mesh.near[path[-1]] if v != path[-2])
        assert not bank.stock[residents+parked].any()
        bank.stock[residents] = 1

        def mark():
            if survey:
                for i in active:
                    grant(arms[i][-1], 3)
                drain(12)

        def drain(count):
            nonlocal withdrawn
            assert bank.stock[parked].sum() == count
            bank.stock[parked] = 0
            withdrawn += count

        mark()
        for i in ("103245" if survey else "41" if mode == "swap" else "14"):
            grant(ring[int(i)])
            if mode != "empty":
                drain(1)
            mark()
        assert int(mesh.stock.sum()) + paid + len(residents) == int(bank.stock.sum()) + withdrawn
        books = {names[u]: bank.words(u).tobytes().hex()
                 for u in np.flatnonzero(bank.credit + bank.debit)}
        assert set(books) <= result["roster"].keys()
        return dict(rounds=rounds, books=books), grants

    for j in range(8):
        header = OPEN[j][1]
        if depth == 3:
            for word in TOUR:
                cases[f"{j}/{word}/survey"], _ = shot(header, word, "survey")
        for word in MATCH[j][1:3]:
            key = f"{j}/{word}/"
            cases[key+"bare"], grants = shot(header, word, "bare")
            cases[key+"swap"], _ = shot(header, word, "swap")
            if depth == 3:
                cases[key+"empty"], _ = shot(header, word, "empty")
                cases[key+"reverse"], _ = shot(header, word, "reverse", grants[::-1])
    return dict(**result, cases=cases)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    data = {}
    for w in (0, 4, 5):
        for d in (1, 3):
            run = record(w, d)
            data[f"{w}/{d}"] = run
            print(w, d, len(run["cases"]), flush=True)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    file = HERE / "release.json.gz"
    if sys.argv[1:] and not file.exists():
        file.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(file.read_bytes()) == raw
    print("All late receivers reproduced.")
