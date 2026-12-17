"""First disclosure on three unlabelled World deliveries of one classical choice."""

import json
from fractions import Fraction as F
from hashlib import sha256
from itertools import pairwise, product
from pathlib import Path

import numpy as np

from . import untagged as u

SOURCE = (
    Path(__file__).parents[2]
    / "research/holography/common/settled/inclusion/journal.json"
)
PIN = "4117ce5aeb6183becffd1e315228da209059f4b7690c091974ff65b948cb908d"
OUT = Path(__file__).with_suffix(".json")
SEED = 202612171429
# True centre and plus. Equal real letters, or a route and letter certificate.
EQUAL = (F(25, 64), F(5, 8))
KNOWN = (F(37, 64), F(1, 8))


def read(a, b, c):
    """One centre inverse, then two plus inverses. Return proof category and letter."""
    if a == b == c < 3:
        return 2, a
    if a == 3 and b == c < 3:
        return 1, b
    if a < 3 and (b != c or b == 3):
        return 0, a
    return 3, 0


def compile_rules(tickets):
    """Produce a stochastic reader from the calibrated weights alone."""
    cuts = [[F(int(x), 1 << 24) for x in row] for row in tickets]
    steps = [
        [v - u for u, v in zip(a, b, strict=True)]
        for a, b in pairwise([[F(0), F(0)], *cuts])
    ]
    upper = [min(d[j] / EQUAL[j] for j in range(2)) for d in steps]
    lower = max((cuts[-1][j] - KNOWN[j]) / EQUAL[j] for j in range(2))
    assert 0 <= lower < sum(upper) < 1
    rules = [
        [(d[j] - EQUAL[j] * w) / KNOWN[j] for d, w in zip(steps, upper, strict=True)]
        for j in range(2)
    ]
    rules.extend([upper, [F(0)] * len(steps)])
    assert all(min(row) >= 0 and sum(row) <= 1 for row in rules)
    return [row + [1 - sum(row)] for row in rules]


def exact(table, rules):
    """Exhaust all receiver paths. The last slot records waiting."""
    result = []
    for source in range(6):
        row = [F(0)] * len(rules[0])
        for a, b, c in product(range(4), repeat=3):
            count = table[0][a][source] * table[1][b][source] * table[1][c][source]
            if not count:
                continue
            group, letter = read(a, b, c)
            assert group in (2, 3, source // 3) and (group == 3 or letter == source % 3)
            row = [
                x + F(count, 512) * y for x, y in zip(row, rules[group], strict=True)
            ]
        result.append(row)
    return result


def bank(rng, law, table, rules):
    probs = np.zeros((4, 4, 4))
    # The receiver sees the three sharp pairs only. No per-launch hidden list.
    for j, p in enumerate(law.flatten()):
        probs += p * np.einsum(
            "a,b,c->abc", table[0, :, j], table[1, :, j], table[1, :, j]
        )
    counts = rng.multinomial(u.N, probs.ravel())
    replies = np.zeros((len(rules[0]), 3), dtype=np.int64)
    for signs, n in zip(product(range(4), repeat=3), counts, strict=True):
        group, letter = read(*signs)
        replies[:, letter] += rng.multinomial(n, list(map(float, rules[group])))
    return {
        "abc": counts.tolist(),
        "disclosures": replies[:-1].tolist(),
        "waiting": int(replies[-1].sum()),
    }


def report():
    pilot = SOURCE.read_bytes()
    assert sha256(pilot).hexdigest() == PIN
    spec = json.loads(pilot)
    sharp = json.loads(u.OUT.read_bytes())
    assert spec["polar_resolution"] == 1 << 24
    for key in ("manifest", "extract"):
        assert spec[key] == sharp[key]
    table = sharp["pair_tables_eighths"]
    rules = compile_rules(spec["admitted"])
    for i, row in enumerate(exact(table, rules)):
        assert sum(row) == 1
        for k, target in enumerate(spec["admitted"], 1):
            assert sum(row[:k]) == F(target[i // 3], 1 << 24)
    rng = np.random.default_rng(SEED)
    banks = [
        {"mode": mode, "sign": s, **bank(rng, p, np.array(table) / 8, rules)}
        for mode, s, p in u.preparations()
    ]
    return {
        "manifest": spec["manifest"],
        "extract": spec["extract"],
        "journal_sha256": PIN,
        "tickets_24": spec["admitted"],
        "seed": SEED,
        "blocks": u.N,
        "settings": ["centre", "plus", "plus"],
        "rules": [list(map(str, row)) for row in rules],
        "banks": banks,
    }


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
