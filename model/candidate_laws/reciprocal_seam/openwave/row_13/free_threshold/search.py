"""Exact coincidences anywhere on the complete sphere, using a modular filter."""

from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
import numpy as np
from sympy import isprime
from ..work_record import check as work

HERE = Path(__file__).resolve().parent
PRIME = work.P


def scan(f, targets):
    payload = " ".join(map(str, [len(f), PRIME, len(targets), *f, *targets])) + "\n"
    with TemporaryDirectory() as tmp:
        exe = Path(tmp) / "match"
        subprocess.run(
            ["c++", "-std=c++17", "-O3", str(HERE / "match.cpp"), "-o", str(exe)],
            check=True,
        )
        text = subprocess.check_output([str(exe)], input=payload, text=True)
    for row in text.splitlines():
        t, *u = map(int, row.split())
        assert len(set(u)) == len(u) == 8
        yield t, (tuple(u[:6]), tuple(u[6:]))


def shots(data):
    for key in ("neutral", "positive"):
        s = data[key]["sites"]
        for row in data[key]["rows"]:
            yield tuple(
                tuple(sorted(i for i, x in zip(s, row["q"], strict=True) if x == v))
                for v in (1, -3)
            )


def compare(m, configs):
    A = m.exact
    f = A[:, 1] % PRIME
    assert isprime(PRIME) and m.den % PRIME == 0 and f[1] != 0
    assert not ((np.outer(f, f) - f[1] * A) % PRIME).any()

    def tag(x):
        return int((sum(f[i] for i in x[0]) - 3 * sum(f[j] for j in x[1])) % PRIME)

    tags = sorted({x for q in configs for x in (tag(q), (-tag(q)) % PRIME)})
    prices = {x: m.work(x) for x in configs}
    by_price = {y: [] for y in set(prices.values())}
    seen = set()
    for t, config in scan(f, tags):
        assert tag(config) == tags[t] and config not in seen
        seen.add(config)
        w = m.work(config)
        if w in by_price:
            by_price[w].append(config)
    matches = [sorted(by_price[prices[x]]) for x in configs]
    assert all(x in y for x, y in zip(configs, matches, strict=True))
    return len(tags), len(seen), matches
