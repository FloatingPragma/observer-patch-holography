"""Separate a transferred lower from the oscillation of a trapped line."""

import argparse
from collections import Counter, defaultdict
from fractions import Fraction as F
from hashlib import sha256
import json
from math import gcd
from pathlib import Path
import subprocess

import numpy as np

from .......electric import CHARGE_THIRDS, swap_term
from ......row_04.confined_birth import acquire as source

HERE = Path(__file__).resolve().parent
OUT = HERE / "readings.json"
FIELD = "f03c0a550c047cdd0fa3a1f424bd6e8b16a0f52a26886147bb3692eb9a023f6e"
PATCHES = "079f45a17cfd0c87268a3910966795e9ed900675f3d52d75651a37bf6ddcd03b"
KEYS = [1596276000 + v for v in (448, 368, 370, 371, 369, 380, 374)]
CONTACTS = [(0, 1), (1, 3), (2, 3), (3, 4), (4, 5), (5, 6)]
# Indices into CONTACTS. A batch consumes no free field steps.
PHASES = [[3, 1, 0, 2, 4], [2, 4, 3, 5], [0, 3, 1, 4, 3, 5]]


def mounted():
    census = source.census
    root = census.DEFAULT
    assert source.mounted(root) == 292
    n = json.loads((root / "manifest.json").read_bytes())["owners"]
    h = census.History(root / "material", n)
    field = np.memmap(root / "material/electric.i8", mode="r", dtype="i1", shape=(n, 8))
    rows = []
    for k in KEYS:
        i = int(np.searchsorted(h.key, np.uint64(k)))
        assert h.key[i] == k and h.core[i] == h.row[i, 47] == h.row[i, 1] == 1
        rows.append([k, i, int(h.row[i, 0]), int(field[i, 6])])
    return rows


def geometry(row, p):
    m, n = row[4:6]
    u = [n // gcd(m, n), -m // gcd(m, n)] + [0] * (len(p["ids"]) - 2)
    d, curl = [], [0] * len(u)
    for i, j in zip(p["left"], p["right"], strict=True):
        a = u[i] - (0 if j < 0 else u[j])
        d.append(a)
        curl[i] += a
        if j >= 0:
            curl[j] -= a
        else:
            assert not a
    assert [6 * c for c in curl] == [
        7 * x * a for x, a in zip(u, p["corners"], strict=True)
    ]
    assert d == [e[7] for e in row[8]] + [0] * (len(d) - len(row[8]))
    return d


def classes(p, d, start, modulus=7):
    # A potential on every registered edge of the connected component.
    links = defaultdict(dict)
    for e, v in zip(p["taps"], d, strict=True):
        a, b = e[0], e[3]
        assert b not in links[a]
        links[a][b], links[b][a] = v, -v
    potential = {start: 0}
    todo = [start]
    while todo:
        i = todo.pop()
        for j, a in links[i].items():
            x = (potential[i] + a) % modulus
            if j not in potential:
                potential[j] = x
                todo.append(j)
            assert potential[j] == x
    return potential


def free_step(x, y):
    y -= x / 3
    return x + 7 * y / 3, y


def trial(row, p, d, batches, pulse):
    assert row[4:7] == [12, 6, 0]
    # Three colours are represented separately to check exact restoration.
    labels = [1, 2, 5, 5, 4, 3, 4]
    tags = list(range(len(labels)))
    slots = {(e[0], e[3]): i for i, e in enumerate(p["taps"])}
    site = slots[KEYS[3], KEYS[4]]
    assert d[site] == 3 and p["e"][site] == 0
    x = y = steady = F(0)
    steps, reads = [], []

    def batch(indices):
        nonlocal x, steady
        writes = []
        for k in indices:
            a, b = CONTACTS[k]
            u, v = KEYS[a], KEYS[b]
            sign = 1 if (u, v) in slots else -1
            i = slots[u, v] if sign == 1 else slots[v, u]
            left, right = labels[tags[a]], labels[tags[b]]
            term = swap_term(left, right)
            assert (term.left, term.right, term.amplitude) == (right, left, 1)
            tags[a], tags[b] = tags[b], tags[a]
            writes.append([i, sign * term.flux])
        dx = sum(d[i] * v for i, v in writes)
        x += dx
        steady += sum(v for i, v in writes if i == site) - F(dx, 14)
        steps.append(
            dict(writes=writes, x=str(x), y=str(y), contact=str(steady + x / 14))
        )
        return dx

    # One common out-and-back, interrupted by a single free step.
    batch([3] if pulse else [])
    x, y = free_step(x, y)
    batch([3] if pulse else [])
    launch = [str(x), str(y)]
    kicks = []
    for i, indices in enumerate(batches):
        kicks.append(batch(indices))
        if i < 2:
            x, y = free_step(x, y)
    assert tags == ([0, 1, 2, 6, 4, 5, 3] if any(batches) else list(range(7)))
    cost = (x * x / 7 + y * y - x * y / 3) / 216
    reads.append(str(x))
    for _ in range(2):
        x, y = free_step(x, y)
        batch([])
        reads.append(str(x))
    return dict(
        launch=launch,
        kicks=kicks,
        final_thirds=[CHARGE_THIRDS[labels[t]] for t in tags],
        contact=[s["contact"] for s in steps[-3:]],
        projected=reads,
        line_work=str(cost),
    ), steps


def run(rows, collider=False):
    assert [r[0] for r in rows] == KEYS
    assert [r[2] for r in rows] == [1, 1, 1, 2, 0, 1, 1]
    assert [r[3] for r in rows] == [1, 1, -3, -3, 0, 1, 0]
    metadata = json.loads((source.archive.CAT / "rest_term/readings.json").read_bytes())
    assert metadata["patches_uncompressed_sha256"] == PATCHES
    registry, readings, checks = [], {}, []
    for row, p, j, writes in source.cases():
        edge = row[8][j]
        a, b = (edge[0], edge[3]) if writes[j] > 0 else (edge[3], edge[0])
        d = geometry(row, p)
        phi = classes(p, d, a)
        # All active seams are in the source component.
        assert all(e[0] in phi and e[3] in phi for e in row[8])
        counts = Counter(phi.values())
        registry.append(
            dict(
                double=a,
                vacancy=b,
                sharp_lower=b if edge[6] else a,
                corners=row[4:6],
                class_sizes=[counts[i] for i in range(7)],
                from_double=sorted(i for i in phi if i != a and phi[i] == 0),
                from_vacancy=sorted(i for i in phi if i != b and phi[i] == phi[b]),
            )
        )
        if a != KEYS[3]:
            continue
        assert b == KEYS[4] and not edge[6] and phi[KEYS[6]] == 0
        assert classes(p, d, a, 14)[KEYS[6]] == 7
        for name, batches, pulse in (
            ("idle", [[], [], []], True),
            ("transfer", PHASES, True),
            ("late", [[], [], sum(PHASES, [])], True),
            ("quiet", PHASES, False),
        ):
            readings[name], steps = trial(row, p, d, batches, pulse)
            checks.append(dict(p=p, d=d, steps=steps))
    assert len(registry) == 26 and len(checks) == 4
    if collider:
        assert sha256(source.FIELD.read_bytes()).hexdigest() == FIELD
        subprocess.run(
            ["node", HERE / "check.mjs", source.FIELD],
            input=json.dumps(checks).encode(),
            check=True,
        )
    return dict(
        release=source.origin.RELEASE,
        run=source.origin.RUN,
        manifest_sha256=source.origin.MANIFEST,
        pairs_sha256=source.origin.PAIRS,
        patches_uncompressed_sha256=PATCHES,
        field_sha256=FIELD,
        sharp_rows=rows,
        contacts=list(map(list, CONTACTS)),
        exchange_batches=PHASES,
        trials=readings,
        register=registry,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mounted", action="store_true")
    parser.add_argument("--write", action="store_true")
    opts = parser.parse_args()
    if not __debug__:
        raise SystemExit("Run with Python assertions enabled")
    result = run(
        mounted() if opts.mounted else json.loads(OUT.read_bytes())["sharp_rows"],
        opts.mounted,
    )
    if opts.write:
        assert opts.mounted
        OUT.write_text(json.dumps(result, indent=2) + "\n")
    assert result == json.loads(OUT.read_bytes())
    print("Verified both source ends of 26 trapped lines and four sharp comparisons.")
