"""Once each worker has received its own threshold, fund one extra payment."""

from pathlib import Path
from runpy import run_path
from collections import Counter


HERE = Path(__file__).resolve().parent
E = run_path(str(HERE.parent / "echo.py"))
C = E["C"]
P = C["P"]
IDS = P["IDS"]
OPEN = ((21, 10, 10), (38, 10, 3), (21, 10, 3), (38, 10, 10))
PAIRS = dict(zip("FBH", P["COMMANDS"], strict=True))
PAIRS.update(L=(21,), R=(10,))
ROUTES = ("", "L", "R", "F", "B", "H", "FB", "BF", "FF", "BB", "HH")
TURNS = P["TURNS"]


def thresholds(route):
    due = {u: [] for u in IDS}
    for j, c in enumerate(route, 1):
        for u in PAIRS[c]:
            due[u].append((64 if c == "H" else 48) * j)
    return due


def simulate(plan, route, pr, trace=None):
    hands = dict(zip(IDS, P["FIRST"], strict=True))
    doors = dict(zip(IDS, P["NEAR"], strict=True))
    due = thresholds(route)
    tally = Counter()
    grants = []
    stock = Counter(plan)
    stock[19] = stock[40] = P["BUDGET"]
    log = {u: bytearray() for u in IDS}
    codes = {(v, u): 3 + j for v, x in P["slots"](pr).items() for j, u in enumerate(x)}
    for half in range(2 * TURNS):
        inbox = {}
        for u in IDS:
            if u % 2 != half % 2:
                continue
            work = min(3, stock[u])
            stock[u] -= work
            for _ in range(work):
                j = hands[u]
                v = doors[u][j]
                hands[u] = (j + 1) % 3
                log[u].append(j)
                if v != 42:
                    inbox.setdefault(v, []).append(codes[v, u])
                    tally[v] += int((v != 8 or u == 19) and (v != 23 or u == 40))
        paid = []
        for v, lst in inbox.items():
            log[v].extend(sorted(lst))
            stock[v] += len(lst)
            if due[v] and tally[v] >= due[v][0]:
                due[v].pop(0)
                stock[v] += 1
                paid.append(v)
        if trace is not None:
            trace.append(tuple(len(log[u]) for u in IDS))
        if paid:
            grants.append((half + 1, sorted(paid)))
    assert not any(due.values())
    return tuple(bytes(log[u]) for u in IDS), grants


def periods(books, pr):
    return tuple(C["read"](pr, books))
