"""Score terminal parity, two-contact rates and full-journal decision limits."""

from collections import Counter, defaultdict, deque
from fractions import Fraction
from functools import cache
from itertools import product
import gzip
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
CHART = runpy.run_path(str(HERE.parents[1] / "levels.py"))


def load(path):
    with gzip.open(path, "rt") as f:
        return json.load(f)


@cache
def peers(u):
    links = []
    for k in range(3):
        v, b = CHART["door"](202, u, k)
        assert CHART["door"](202, v, b) == (u, k)
        links.append(v)
    return links


def decode(words, roster):
    sent, received = Counter(), Counter()
    out = defaultdict(deque)
    for name, tape in words.items():
        u = int(name)
        doors = roster[name]
        for w in bytes.fromhex(tape):
            assert 0 <= w < 6
            if w < 3:
                v = doors[w]
                sent[u, v] += 1
                out[u].append(v)
            else:
                v = sorted(doors)[w - 3]
                received[v, u] += 1
    assert sent == received
    return sent, out


def walk(words, roster, source):
    sent, out = decode(words, roster)
    path = [source]
    while out[path[-1]]:
        path.append(out[path[-1]].popleft())
    assert len(path) - 1 == sent.total()
    return path


def calibrated_switches(layout):
    prior = load(HERE.parent / "routing/books.json.gz")
    gates = layout["cells"]
    ports = layout["ports"]
    seen = defaultdict(set)
    for key, words in prior["trials"].items():
        pattern, i = key.split("/")
        if not pattern.isdigit():
            continue
        path = walk(words, prior["doors"], prior["sources"][int(i)])
        for j in (2, 3):
            block = [u for u in path if u in gates[j]]
            if not block:
                continue
            p = ports[j]
            start = gates[j].index(block[0])
            end = gates[j].index(block[-1])
            incoming = p[:2].index(start)
            outgoing = p[2:].index(end)
            assert outgoing == incoming ^ int(pattern[j])
            seen[j].add((incoming, int(pattern[j])))
    assert all(seen[j] == set(product(range(2), repeat=2)) for j in (2, 3))


def accuracy(values):
    groups = defaultdict(Counter)
    for (a, b), symbols in values.items():
        groups[symbols][a ^ b] += 1
    return Fraction(sum(max(c.values()) for c in groups.values()), len(values))


def finite_bound():
    # Each branch can stop and predict a constant, or read the other bit and
    # implement any binary response. This also permits needless second reads.
    stop = [(False, (c, c)) for c in (0, 1)]
    query = [(True, t) for t in product(range(2), repeat=2)]
    best = {}
    for first in (0, 1):
        for branches in product(stop + query, repeat=2):
            correct = touches = 0
            for bits in product(range(2), repeat=2):
                read, table = branches[bits[first]]
                correct += int(table[bits[1 - first]] == (bits[0] ^ bits[1]))
                touches += int(read)
            assert 2 * correct <= 4 + touches
            best[touches] = max(correct, best.get(touches, 0))
    assert best == {0: 2, 2: 3, 4: 4}


def main():
    finite_bound()
    d = load(HERE / "books.json.gz")
    layout = json.loads((HERE.parent / "routing/layout.json").read_text())
    calibrated_switches(layout)
    gates = [
        {
            u
            for k, u in enumerate(layout["cells"][j])
            if layout["settingPairs"][j][0][k] != layout["settingPairs"][j][1][k]
        }
        for j in (2, 3)
    ]
    assert gates == [{1877, 1884}, {1841, 1845}]
    bare = d["trials"]
    roster = d["rosters"]
    close = {int(u): v for u, v in d["close"].items()}
    assert all(row == peers(int(u)) for u, row in roster.items())
    assert all(not CHART["drains"](202, int(u)) for u in roster)
    assert len(bare) == 48 and set(close) == {1898, 1861, 328, 1850}
    outputs = {}
    for mode in ("parallel", "conditional", "serial"):
        for selector in (0, 1):
            all_books, receivers, terminal = {}, {}, {}
            both = 0
            for a, b in product(range(2), repeat=2):
                key = f"{mode}/{selector}/{a}{b}"
                for emit in (0, 1):
                    data = bare[f"{key}/{emit}"]
                    science = data["science"]
                    closed = data["closed"]
                    paid, _ = decode(science, roster)
                    total, _ = decode(closed, roster)
                    assert total == paid + Counter((c, u) for u, c in close.items())
                    for u, c in close.items():
                        name = str(u)
                        original = science.get(name, "")
                        assert (
                            closed[name]
                            == original
                            + bytes([3 + sorted(roster[name]).index(c)]).hex()
                        )
                    if not emit:
                        assert not science
                        continue
                    path = walk(science, roster, 1940)
                    assert path[:2] == [1940, 2035] and path[-1] in close
                    # Net local science credit equals one exactly at the
                    # final parked payment; intermediate receivers can forward.
                    net = Counter()
                    for (u, v), n in paid.items():
                        net[u] -= n
                        net[v] += n
                    assert +net == Counter({path[-1]: 1}) and -net == Counter({1940: 1})
                    outlets = tuple(
                        u
                        for u in close
                        if sum(
                            1 if w >= 3 else -1
                            for w in bytes.fromhex(closed[str(u)])[:-1]
                        )
                        == 1
                    )
                    assert outlets == (path[-1],)
                    terminal[a, b] = outlets[0]
                    receivers[a, b] = tuple(closed[str(u)] for u in close)
                    all_books[a, b] = tuple(sorted(closed.items()))
                    seen = tuple(bool(g.intersection(path[:-1])) for g in gates)
                    expected = (
                        (False, True)
                        if selector
                        else (
                            True,
                            mode == "serial" or (mode == "conditional" and not a),
                        )
                    )
                    assert seen == expected
                    both += int(all(seen))
            fraction = Fraction(both, 4)
            bound = (1 + fraction) / 2
            assert (
                accuracy(terminal)
                == accuracy(receivers)
                == accuracy(all_books)
                == bound
            )
            if mode == "serial" and not selector:
                assert all(
                    t == (328 if a == b else 1850) for (a, b), t in terminal.items()
                )
            if mode == "parallel":
                for (a, b), t in terminal.items():
                    assert t == ((1850, 328)[b] if selector else (1898, 1861)[a])
            outputs[mode, selector] = terminal
            print(mode, selector, "both encounters", fraction, "best parity", bound)
    # Two fresh, independently released units can be sent one through each
    # parallel line on the same hidden gate installation.
    two = {
        s: tuple(outputs["parallel", i][s] for i in (0, 1))
        for s in product(range(2), repeat=2)
    }
    assert len(set(two.values())) == 4 and accuracy(two) == 1
    # A balanced coherent pair of paths with independently supplied phase signs,
    # then a balanced linear recombination: exact one-pass control prediction.
    for a, b in product(range(2), repeat=2):
        s, t = (-1) ** a, (-1) ** b
        assert (Fraction((s + t) ** 2, 4), Fraction((s - t) ** 2, 4)) == (
            int(a == b),
            int(a != b),
        )
    print(
        "Two parallel releases recover both bits. One coherent phase query would give parity exactly under its calibrated assumptions."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
