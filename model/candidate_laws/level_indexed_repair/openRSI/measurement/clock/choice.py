"""Separate a returning count from W's available records, with a late-choice bound."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
from itertools import product
import json
from math import cos, pi, sin, sqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUTSIDE = (
    HERE
    / "../../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/two_returns/orbit/source/live/outside"
)
DIGEST = "96132646e78de1804a25c5cbe1c6f5a136defbf8bf170320239ca9a71cf850db"
COMMANDS = ("00", "10", "01", "11")
WINDOWS = (13, 45, 77)


def stream(run, w, slot):
    """Read the U counts on the door from V. Positions are one-based."""
    doors = (v - 3 for v in bytes.fromhex(run["words"][str(w)]) if v >= 3)
    r = [0] + [u for d, u in zip(doors, run["marks"][1], strict=True) if d == slot]
    return r, {t: r[t + 2] - r[t + 1] for t in range(1, len(r) - 2)}


def books():
    raw = decompress((OUTSIDE / "books.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    for lab in json.loads(raw):
        w = lab["w"]
        v = {663001: 663006, 1728335: 1728332}[w]
        slot = lab["chart"][str(w)][1].index(v)
        yield (
            w,
            {
                (q, cmd): stream(lab["runs"][str(q) + cmd], w, slot)
                for q, cmd in product(range(8), COMMANDS)
            },
        )


def splits(panel, t):
    groups = {}
    for label, x in panel.items():
        groups.setdefault(x[t], {})[label] = x
    return groups.values()


def possible(panel, dates, budget):
    if len(panel) == 1:
        return True
    if not budget:
        return False
    for i, t in enumerate(dates):
        parts = splits(panel, t)
        if len(parts) > 1 and all(
            possible(group, dates[i + 1 :], budget - 1) for group in parts
        ):
            return True
    return False


def policy(panel, starts):
    if not starts:
        return next(iter(panel)) if len(panel) == 1 else None
    start = starts[0]
    for t in range(start, start + 4):
        decisions = {}
        for group in splits(panel, t):
            node = policy(group, starts[1:])
            if node is None:
                break
            decisions[next(iter(group.values()))[t]] = node
        else:
            return t, decisions
    return None


def decode(tree, x):
    for _ in WINDOWS:
        t, children = tree
        tree = children[x[t]]
    return tree


def test(w, data):
    from itertools import combinations

    dates = [t for b in WINDOWS for t in range(b, b + 16)]
    table = [data[q, "00"][1] for q in range(8)]
    forecast = {
        (q, s): {
            t: table[(q + sum(map(int, s[:i]))) % 8][t]
            for i, b in enumerate(WINDOWS)
            for t in range(b, b + 16)
        }
        for q, s in data
    }
    assert len(forecast) == 32
    assert all(
        all(data[key][1][t] == x[t] for t in dates) for key, x in forecast.items()
    )
    for b in WINDOWS:
        assert len({tuple(x[t] for t in range(b, b + 16)) for x in table}) == 8
    for cmd in COMMANDS:
        assert Counter(
            tuple(data[q, cmd][1][t] for t in dates[-16:]) for q in range(8)
        ) == Counter(tuple(x[t] for t in dates[-16:]) for x in table)

    def high(x, b):
        score = 0
        for t in range(b, b + 4):
            a, r = divmod(sum(table[q][t] for q in (0, 2, 4, 6)) - 3, 3)
            score += int(a < x[t] < a + r + 2)
        assert score in (1, 3)
        return int(score == 3)

    if w == 663001:
        initial = (0, 5, 2, 1)
        for cmd, expected in (
            ("00", (initial,) * 3),
            ("11", (initial, (2, 0, 4, 2), (5, 3, 1, 0))),
        ):
            x = data[0, cmd][1]
            assert tuple(tuple(x[b + i] for i in range(4)) for b in WINDOWS) == expected
            assert tuple(1 + 2 * high(x, b) for b in WINDOWS) == (
                1,
                3 if cmd == "11" else 1,
                1,
            )

    fixed = (13, 14, 45, 78)
    lookup = {tuple(x[t] for t in fixed): label for label, x in forecast.items()}
    assert len(lookup) == 32
    best = max(
        len({(x[t], x[u], x[v]) for x in forecast.values()})
        for t, u, v in combinations(dates, 3)
    )
    assert best == 31
    assert not possible(forecast, dates, 2)
    tree = policy(forecast, WINDOWS)
    assert tree and tree[0] == 13
    for (q, cmd), (_, x) in data.items():
        assert lookup[tuple(x[t] for t in fixed)] == decode(tree, x) == (q, cmd)
        a, b, c = (high(x, start) for start in WINDOWS)
        assert (a ^ b, b ^ c) == tuple(map(int, cmd))
        assert a == ((q % 2) ^ (w == 1728335))
    print(w, "best fixed triple", best, "of 32. Adaptive tree", tree)


def tradeoff():
    # Joint effects (I + u a X + v b Z)/4. Test positivity and saturation.
    for j, k, angle in product(range(11), repeat=3):
        b, p, theta = j / 10, k / 10, pi * angle / 10
        a = sqrt(1 - b * b)
        delta = (1 - b) / 2
        bloch = 2 * sqrt(p * (1 - p))
        # Input relative phase puts the difference of the X means along +X.
        means = []
        for phase in ((pi - theta) / 2, (pi + theta) / 2):
            probs = {}
            for u, v in product((-1, 1), repeat=2):
                lo, hi, off = 1 - v * b, 1 + v * b, u * a
                assert min(lo, hi, lo * hi - off * off) > -1e-14
                probs[u, v] = (p * hi + (1 - p) * lo + off * bloch * cos(phase)) / 4
            assert min(probs.values()) > -1e-14
            assert abs(sum(probs.values()) - 1) < 1e-14
            means.append(sum(u * value for (u, _), value in probs.items()))
        bound = bloch * sin(theta / 2) * 2 * sqrt(delta * (1 - delta))
        assert abs((means[0] - means[1]) / 2 - bound) < 1e-14


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    samples = dict(books())
    assert sorted(samples) == [663001, 1728335]
    for station, records in samples.items():
        test(station, records)
    tradeoff()
    print("64 command histories, 1331 joint measurements checked")
