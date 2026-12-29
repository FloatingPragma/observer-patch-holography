"""Recover the science strand and test first/last coefficients of amplitude products."""

from collections import Counter, defaultdict, deque
from functools import lru_cache
from itertools import product
from pathlib import Path
from runpy import run_path
from fractions import Fraction
import gzip
import json

HERE = Path(__file__).resolve().parent
ORIGINAL = run_path(str(HERE.parent / "read.py"))


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def inspect(level):
    data = load(HERE / f"level{level}.json.gz")
    old = load(HERE.parent / f"level{level}.json.gz")
    assert data["names"][:12] == old["names"][:12]
    ref = {h: i for i, h in enumerate(ORIGINAL["roots"]())}
    original = [
        ORIGINAL["book"](w, old["chart"], old["ticks"])[0] for w in old["books"]
    ]
    outputs = (8, 9)
    motors = (12, 13)
    words = [bytes.fromhex(w) for w in data["words"]]

    @lru_cache(maxsize=None)
    def trace(src, pages):
        got, sent = Counter(), Counter()
        history = defaultdict(deque)
        ticks = Counter()
        reading = None
        for u, page in enumerate(pages):
            near, inputs = data["chart"][u]
            for byte in words[page]:
                assert 0 <= byte < 6
                if byte < 3:
                    v = near[byte]
                    sent[u, v] += 1
                    assert u in (*range(5), *motors)
                    if u < 5:
                        history[u].append(("pay", v))
                else:
                    v = inputs[byte - 3]
                    got[v, u] += 1
                    if v not in motors:
                        history[u].append(("receive", v))
                    if u in outputs:
                        k = outputs.index(u)
                        if v == motors[k]:
                            ticks[u] += 1
                        else:
                            assert v == u - 6 and reading is None
                            reading = (u - 6, ticks[u])
        assert got == sent
        for j, m in enumerate(motors):
            assert set(data["chart"][m][0]).isdisjoint(range(6))
            assert all(sent[m, v] == ticks[outputs[j]] for v in data["chart"][m][0])
        path = [] if src is None else [src]
        while path and path[-1] in range(5):
            u = path[-1]
            op, v = history[u].popleft()
            assert op == "pay" and history[v].popleft() == ("receive", u)
            path.append(v)
        assert not any(history.values())
        assert (reading is not None) == bool(path and path[-1] in outputs)
        if reading and src in (0, 1):
            assert (1, 2) in zip(path, path[1:])
        return tuple(path), reading, tuple(ticks[u] for u in outputs)

    expected = None
    for name, g in data["groups"].items():
        rates = tuple(g["rates"])
        closing = tuple(1 + data["span"] * r for r in rates)
        assert rates == ({"equal": (1, 1), "unequal": (2, 3)}[name])
        assert trace(None, tuple(g["blank"])) == ((), None, closing)
        for j, src in enumerate((2, 3)):
            assert trace(src, tuple(g["direct"][j])) == (
                (src, src + 6),
                (src, 1 + rates[j]),
                closing,
            )
        assert len(g["runs"]) == 729
        populations = {
            key: [[Counter() for _ in range(2)] for _ in range(2)]
            for key in ("all", "recurrent")
        }
        for h, row in zip(product(range(3), repeat=6), g["runs"], strict=True):
            assert len(row) == 2
            reached = set()
            for src, tickets in enumerate(row):
                path, out, finished = trace(src, tuple(tickets))
                assert (
                    finished == closing
                    and path[0] == src
                    and path[-1] in (5, *range(6, 12))
                )
                if h in ref:
                    history = original[old["runs"]["science-first"][6 * ref[h] + src]]
                    _, earlier = ORIGINAL["strand"](history, h, src)
                    stop = earlier.index(5) + 1 if 5 in earlier else len(earlier)
                    assert path == earlier[:stop]
                if out is None:
                    continue
                receiver, date = out
                reached.add(receiver)
                j = receiver - 2
                assert date == 1 + rates[j] * (len(path) - 1)
                interval = (date - 1) // rates[j]
                for key in ("all", "recurrent") if h in ref else ("all",):
                    populations[key][j][src][interval] += 1
            # Each fixed opening admits a separate rank-one amplitude table.
            assert len(reached) <= 1
        if expected is None:
            expected = populations
        assert expected == populations
    return expected


def check(pop):
    assert pop["recurrent"] == [
        [{3: 8, 5: 5}, {2: 21, 4: 21, 6: 5}],
        [{4: 3, 6: 2}, {3: 8, 5: 8, 7: 2}],
    ]
    assert pop["all"] == [
        [{3: 27, 5: 9}, {2: 81, 4: 54, 6: 9}],
        [{4: 9, 6: 3}, {3: 27, 5: 18, 7: 3}],
    ]
    for label, rows in pop.items():
        a, b, c, d = [h for row in rows for h in row]
        for edge in (min, max):
            i, j, k, last = map(edge, (a, b, c, d))
            assert i + last == j + k
            lhs, rhs = a[i] * d[last], b[j] * c[k]
            if edge == min and label == "recurrent":
                assert (lhs, rhs) == (64, 63)
                tol = Fraction(1, 40)
                assert (8 - tol) ** 2 == (21 + tol) * (3 + tol)
            else:
                assert lhs == rhs
    # Across the full independent ensemble, choose positive real amplitudes
    # sqrt(count/729) in every occupied bin. The second row is then precisely
    # z/sqrt(3) times the first at both sources, as a polynomial.
    for left, right in zip(*pop["all"], strict=True):
        assert left == {t - 1: 3 * v for t, v in right.items()}


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    result = inspect(1)
    assert result == inspect(202)
    check(result)
    print(
        "Two calibrated clocks, all losses and all 729 openings agree across both levels."
    )
    print("Earliest Born coefficient products on 320 recurrent openings: 64 vs 63.")
    print(
        "Full 729-opening control admits a rank-one amplitude for every measured bin."
    )
