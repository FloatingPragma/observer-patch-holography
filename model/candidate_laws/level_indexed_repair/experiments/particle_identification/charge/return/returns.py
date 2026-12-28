"""Follow the single excess by bilateral payments. Score the later door assay separately."""

from collections import Counter, deque
import gzip
from itertools import product
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from read import calibrate, read_meter, verify  # noqa: E402

# Rows are approaches, columns are 0,+1,-1 on the earlier assay.
DONORS = (32670748, 32676866, 33358336)
GRID = (
    (32670826, 32676880, 32676982),
    (32674418, 32674326, 32674404),
    (33360916, 32674332, 33360904),
)
LAUNCHER = GRID[1][1]
LEAD = (
    32670726,
    32670723,
    32670744,
    32670733,
    33358354,
    33358359,
    33358356,
    33358451,
    33358460,
    33358437,
    33358346,
    33358363,
    33358366,
)
STOP = (33358365,)
SHORT = (33358361, 33358338)
LONG = (33358361, 33358348, 33363987, 33363996, 33363973, 33358338)
BYPASS = (33358361, 33358348, 33363987, 33363990)
BACK = (33358343, 33358340, 32670723, 32670726, 32670725)
FINISH = (
    (32670748, 32670751, 32670746),
    (
        32670748,
        32670725,
        32676866,
        32676889,
        32676894,
        32676893,
        32676882,
        32674317,
        32674318,
        32674313,
        32674400,
    ),
    (32670726, 32670721, 32676864, 32674305, 32674310),
)
EXITS = (STOP, SHORT, SHORT, LONG, BYPASS)


def packet(filename):
    return json.loads(gzip.decompress(filename.read_bytes()))


def trail(stage, roster, funded):
    """All other stations are settled. Consume the unique next issue and its receipt."""
    (u,) = stage["grants"]
    assert funded[u] == 1
    words = {int(k): deque(bytes.fromhex(s)) for k, s in stage["books"].items()}
    path = [u]
    clocks = Counter()
    while True:
        k = words[u].popleft()
        assert k < 3
        v = roster[str(u)][0][k]
        path.append(v)
        if v // 2 % 257 == 139:
            assert v == STOP[0]
            break
        slot = words[v].popleft() - 3
        assert 0 <= slot < 3 and roster[str(v)][1][slot] == u
        clocks[v] += 1
        if not funded[v]:
            assert clocks[v] == 1
            break
        u = v
    assert not any(words.values())
    return tuple(path), clocks


def check():
    d = packet(HERE / "books.json.gz")
    original = packet(HERE.parent / "books.json.gz")
    for name in ("support", "sites", "paths", "outlets"):
        assert d[name] == original[name]
    q, offsets = calibrate(d)
    assert (q, offsets) == calibrate(original)
    for r, roster in enumerate(d["rosters"]):
        earlier = original["rosters"][r]
        for u, (doors, incoming) in roster.items():
            active = [v for v in doors if v // 2 % 257 != 139]
            assert incoming == sorted(active, reverse=bool(r))
            if u in earlier:
                assert [doors, incoming] == earlier[u]
    assert set(d["cases"]) == {
        f"{r}/{x}/{m}" for r, x, m in product(range(2), range(2), range(5))
    }
    results = {}
    zeros = set()
    setup_stocks = set()
    standards = 0
    for label, case in d["cases"].items():
        r, x, m = map(int, label.split("/"))
        roster = d["rosters"][r]
        ready, hands = Counter(d["parked"]), {}
        expected = [
            (32674323, LAUNCHER)[x],
            (33358338, 33358361)[m >= 3],
            (33363996, 33363987)[m in (2, 4)],
            (32676932, 32677318)[x],
        ]
        if m:
            expected.append(33358366)
        assert case["setup"]["grants"] == expected
        setup, drains = verify(case["setup"], roster, ready, hands)
        assert drains == 1 + bool(m)
        assert setup[expected[3], 32677315, 0] == 1
        assert setup[33358366, STOP[0], 0] == bool(m)
        for i, (gate, target) in enumerate(
            ((LAUNCHER, 32674323), (33358361, 33358338), (33363987, 33363996))
        ):
            assert setup[gate, target, 0] == int(expected[i] == gate)
        assert sum(setup.values()) == drains + x + int(m >= 3) + int(m in (2, 4))
        setup_stocks.add(tuple(sorted(ready.items())))
        # Calibrate each gate and task with one independent deposit, on copies.
        first = {
            33358366: (33358361 if m else STOP[0]),
            33358361: (33358348 if m >= 3 else 33358338),
            33363987: (33363990 if m in (2, 4) else 33363996),
        }
        first.update({p[-2]: p[-1] for p in FINISH})
        assert set(map(int, case["standards"])) == set(first)
        for payer, target in first.items():
            stage = case["standards"][str(payer)]
            verify(stage, roster, ready.copy(), hands.copy())
            path, _ = trail(stage, roster, ready)
            assert path[:2] == (payer, target)
            if payer in {p[-2] for p in FINISH} or target == BYPASS[-1]:
                assert len(path) == 2
            standards += 1
        shots = case["shots"]
        quiet = read_meter(shots["blank"]["probe"], offsets)
        zeros.add(quiet)
        menu = {v: (i, i) for i, v in enumerate(DONORS)}
        menu.update(
            {v: (i, j) for i, row in enumerate(GRID) for j, v in enumerate(row)}
        )
        menu[LAUNCHER] = (2 - x, 1)
        assert set(shots) == {"blank", *map(str, menu)}
        for key, shot in shots.items():
            stock, last = ready.copy(), hands.copy()
            flight, probe = shot["flight"], shot["probe"]
            verify(flight, roster, stock, last)
            assert all(stock[u] == 1 for u in d["sites"])
            verify(probe, roster, stock, last)
            if key == "blank":
                assert flight == dict(grants=[], books={})
                continue
            source = int(key)
            i, j = menu[source]
            value = read_meter(probe, offsets)
            assert (value - quiet) % 3 == j == q.get(source, 0)
            path, clocks = trail(flight, roster, ready)
            approach = tuple(original["paths"][i]) + (LEAD[-1],)
            asserted = approach + EXITS[m]
            if m in (1, 2, 3):
                asserted += BACK + FINISH[i]
            skip = 0 if source in DONORS else 8
            assert path[0] == source and path[skip:] == asserted
            assert all(clocks[u] == 1 for u in LEAD[2:])
            assert clocks[32670723] == (2 if m in (1, 2, 3) else 1)
            assert all(
                path[n + 1] == first[u] for n, u in enumerate(path[:-1]) if u in first
            )
            results[r, x, m, source] = (value, path)
    assert len(zeros) == len(setup_stocks) == 1
    for (r, x, m, source), (value, path) in results.items():
        assert results[1 - r, x, m, source] == (value, path)
        assert results[r, 1 - x, m, source][0] == value
        if m in (1, 2):
            assert results[r, x, 3 - m, source] == (value, path)
        if source == LAUNCHER:
            alternate = results[r, 1 - x, m, source][1]
            assert path[10:22] == alternate[10:22] == LEAD[:12]
            assert (path[-1] != alternate[-1]) == (m in (1, 2, 3))
        else:
            assert results[r, 1 - x, m, source][1] == path
    for r, m in product(range(2), (1, 2, 3)):
        crossed = {
            (results[r, 1, m, s][0], results[r, 1, m, s][1][-1])
            for row in GRID
            for s in row
        }
        assert crossed == set(product(range(3), (f[-1] for f in FINISH)))
    print(len(results), "flights,", len(d["cases"]), "blanks,", standards, "standards.")
    print("Endpoints", sorted(Counter(p[-1] for _, p in results.values()).items()))
    print(
        "All nine meter/endpoint combinations on both returns. Common blank:",
        zeros.pop(),
    )


if __name__ == "__main__":
    if not __debug__:
        sys.exit("Enable assertions.")
    check()
