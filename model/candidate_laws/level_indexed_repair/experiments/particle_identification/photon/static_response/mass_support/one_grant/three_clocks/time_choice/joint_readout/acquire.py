"""Return one captured surplus, then buy three local tests of its retained reports."""

from dataclasses import replace
import gzip
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parents[1] / "acquire.py"))
S, mounted = LAB["S"], LAB["SERVICE"]["mounted"]
ROOTS = run_path(str(HERE.parents[2] / "read.py"))["roots"]()
INK = (1, 2, 4, 8, 14, 13, 11, 7)
PROBES = (1, 3, 5)
AXES = (3, 5, 9)


def acquire(level, width):
    mesh, _, _, _, offsets, hands, ring, rim, motors = LAB["apparatus"](
        level, width, range(6)
    )
    motor, catch = motors[0], rim[0]

    def name(u):
        return 2 * int(mesh.names[u // 2]) + u % 2

    def aim(u, v):
        hands[u] = list(mesh.near[u]).index(v)

    aim(catch, ring[0])
    # Three disjoint trees with a three-bond path from each ink to its rim.
    sites = (
        ring
        + rim
        + [motor]
        + sorted((int(i) for i in mesh.near[motor] if i != catch), key=name)
    )
    blocked = set(sites)
    trees = []
    mask = np.zeros_like(mesh.mask)
    for j in PROBES:
        rows = [(rim[j],)]
        for _ in range(3):
            rows = [
                (int(w), *p)
                for p in rows
                for w in mesh.near[p[0]]
                if w < mesh.sink and w not in blocked and w not in p
            ]
        choices = []
        parents = {}
        for p in sorted(rows, key=lambda p: tuple(map(name, p))):
            if any(u in parents and parents[u] != v for u, v in zip(p, p[1:])):
                continue
            if p[0] in parents:
                continue
            choices.append((*p, ring[j]))
            parents.update(zip(p, p[1:]))
            if len(choices) == 3:
                break
        assert len(choices) == 3
        for p, m in zip(choices, AXES, strict=True):
            mask[p[0]] = m
            for u, v in zip(p, p[1:]):
                aim(u, v)
        sites.extend(sorted(parents, key=name))
        blocked.update(parents)
        trees.append(choices)
    idx = {u: i for i, u in enumerate(sites)}
    assert len(idx) == len(sites)
    chart = [
        [[idx.get(int(w)) for w in row] for row in (mesh.near[u], mesh.priority[u])]
        for u in sites
    ]
    stock = np.zeros_like(mesh.stock)
    stock[sites] = 1
    words = {}

    def snapshot(b):
        out = tuple(b.words(u).tobytes().hex() for u in sites)
        assert sum(map(len, out)) == 2 * int((b.credit + b.debit).sum())
        return [words.setdefault(x, len(words)) for x in out]

    def trial(j, k, signal, mode):
        # When j=0<k, station 0 visits 1 and returns before the exit.
        h = (
            (1, 0) + (1,) * (k - 1) + (0,) * (5 - k)
            if j == 0 < k
            else (2,) + (0,) * j + (1,) * (k - j) + (0,) * (5 - k)
        )
        assert h in ROOTS
        hands[ring] = [(a + b) % 3 for a, b in zip(h, offsets, strict=True)]
        initial = mask.copy()
        initial[ring[j]] = signal
        cold = S.Settlement(
            replace(mesh, stock=stock, mask=initial, hand=hands.copy())
        ).advance()
        assert cold.settled and not (cold.debit + cold.credit).any()
        seed = {} if mode == "dark" else {ring[j]: 1}
        b = S.reserve(cold, {motor: 42, **seed})
        S.advance_reserved(b, {motor: 42}, limit=0)
        span = 3 if j == 0 < k else j + 1
        assert mounted(b, [motor] * 3 * (14 - span)) == 0
        if seed:
            S.advance_reserved(b, seed, limit=0)

        def move(bank):
            (u,) = [u for u in ring if bank.stock[u] > 1]
            assert mounted(bank, [u]) == 0
            return idx[u]

        outbound = []
        for _ in range(span):
            assert mounted(b, [motor] * 3) == 0
            if seed:
                outbound.append(move(b))
        assert b.credit[catch] == 14 + bool(seed)
        assert all(b.stock[u] == 1 for u in ring)
        before = snapshot(b)
        b.stock[catch] -= 14  # external custody of signed motor deposits
        back = []
        if mode != "park":
            status = mounted(b, [catch])
            assert status == (0 if seed else 8)
            if seed:
                while any(b.stock[u] > 1 for u in ring):
                    back.append(move(b))
                    if (mode == "four" and len(back) == 2) or (
                        mode == "two" and len(back) == 4
                    ):
                        break
        b.stock[catch] += 14  # kept here without further visits
        after = snapshot(b)
        branches = {}
        for axes in product(range(3), repeat=3):
            paths = [tree[i] for tree, i in zip(trees, axes, strict=True)]
            grants = {p[0]: 1 for p in paths}
            probe = S.reserve(b, grants)
            S.advance_reserved(probe, grants, limit=0)
            for p in paths:
                assert mounted(probe, list(p)) == 0
            branches["".join(map(str, axes))] = snapshot(probe)
        return dict(
            opening=ROOTS.index(h),
            outbound=outbound,
            before=before,
            back=back,
            after=after,
            branches=branches,
        )

    cases = {}
    for k in range(6):
        for j in range(k + 1):
            for signal in INK:
                modes = ["full"]
                if j == k == 0:
                    modes += ["park", "four", "two", "dark"]
                for mode in modes:
                    cases[f"{j}/{k}/{signal}/{mode}"] = trial(j, k, signal, mode)
    return dict(
        names=list(map(name, sites)),
        chart=chart,
        trees=[[[idx[u] for u in p] for p in tree] for tree in trees],
        cases=cases,
        words=list(words),
    )


if __name__ == "__main__":
    assert __debug__ and sys.argv[1:] in ([], ["--record"])
    for level in (1, 202):
        data = acquire(level, 4)
        if level == 202:
            assert data == acquire(202, 6)
        payload = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
        path = HERE / f"level{level}.json.gz"
        if sys.argv[1:]:
            with path.open("xb") as output:
                output.write(gzip.compress(payload, mtime=0))
        assert gzip.decompress(path.read_bytes()) == payload
        print(
            level,
            len(data["cases"]),
            "prefixes with 27 downstream choices each",
            flush=True,
        )
