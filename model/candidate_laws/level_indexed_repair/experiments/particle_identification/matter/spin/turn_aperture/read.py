"""Infer the binary turn table from paired native tickets and test fixed qubit axes."""

import ast
from collections import Counter, defaultdict, deque
from fractions import Fraction as F
import gzip
import json
from math import sqrt
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[4]


def group_and_stars():
    (node,) = (
        s
        for s in ast.parse((LAW / "screen.py").read_text()).body
        if isinstance(s, ast.Assign)
        and isinstance(s.targets[0], ast.Name)
        and s.targets[0].id == "FACES"
    )
    faces = ast.literal_eval(node.value)
    third = {(f[i], f[(i + 1) % 3]): f[(i + 2) % 3] for f in faces for i in range(3)}
    rotations = set()
    for a, b in third:
        m = {0: a, 1: b}
        while len(m) < 12:
            old = len(m)
            for (u, v), t in third.items():
                if u in m and v in m:
                    dest = third[m[u], m[v]]
                    assert m.setdefault(t, dest) == dest
            assert len(m) > old
        rotations.add(tuple(m[i] for i in range(12)))
    assert len(rotations) == 60
    stars = [set().union(*(f for f in faces if i in f)) for i in range(12)]
    return faces, rotations, stars


def flight(books, roster, source, w, clock, last):
    sent, received, fifo = Counter(), Counter(), defaultdict(deque)
    w_credits = []
    for site, tape in books.items():
        u = int(site)
        sides, priority = roster[site]
        for op in bytes.fromhex(tape):
            assert 0 <= op < 6
            if op < 3:
                v = sides[op]
                sent[u, v] += 1
                fifo[u].append(v)
            else:
                v = priority[op - 3]
                received[v, u] += 1
                if u == w:
                    w_credits.append(v)
    assert sent == received
    assert list(fifo.pop(clock)) == [w]
    assert w_credits in ([last, clock], [clock])
    path = [] if source is None else [source]
    while path and fifo[path[-1]]:
        path.append(fifo[path[-1]].popleft())
    assert all(not tail for tail in fifo.values())
    return path, len(w_credits) == 2


def run():
    data = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    layout, roster, books = (data[k] for k in ("design", "rosters", "books"))
    faces, group, stars = group_and_stars()
    r = tuple(layout["turn"])
    ident = tuple(range(12))
    assert r in group and r[0] == 0 and r[1] == 2
    powers = [ident]
    for _ in range(5):
        powers.append(tuple(r[v] for v in powers[-1]))
    assert len(set(powers)) == 5 and powers[-1] == ident
    opposite = [next(j for j in range(12) if s.isdisjoint(stars[j])) for s in stars]
    w, y, clock = [layout[k] for k in ("detector", "last", "clock")]
    source, dest, tree = (
        layout["sources"],
        layout["gates"],
        {int(k): v for k, v in layout["tree"].items()},
    )
    gates = set(dest)
    for guides in layout["guides"]:
        parts = [u for route in guides for u in route[:-1]]
        assert len(parts) == len(set(parts)) and set(parts).isdisjoint(
            {*tree, w, clock}
        )
    for v, u in enumerate(dest):
        f = layout["poles"][str(v)]
        assert u // 2 == 4 ** layout["level"] * f + 4 ** (layout["level"] - 1) * faces[
            f
        ].index(v)
        assert source[v] == u + 1
        if r[v] != v:
            j = layout["poles"][str(r[v])]
            assert {r[z] for z in faces[f]} == set(faces[j])
    answers = {}
    suffix_comparisons = 0
    for key, pages in books.items():
        k, v, setting = key.split("/")
        k, v = int(k), int(v)
        route, hit = flight(pages, roster, None if v < 0 else source[v], w, clock, y)
        if v < 0:
            assert not hit and not route and setting == "all"
            continue
        j = powers[k][v]
        crossed = [u for u in route if u in gates]
        assert crossed == [dest[j]]
        stop = route.index(dest[j])
        assert (
            route[: stop + 1] == layout["guides"][k][v]
            and route[1] == layout["inputs"][v]
        )
        assert route[stop - 1] == layout["inlets"][j]
        expected = setting == "all" or (setting != "none" and j in stars[int(setting)])
        assert hit == expected and route[-1] == (w if hit else dest[j])
        assert all(tree[a] == b for a, b in zip(route[stop:], route[stop + 1 :]))
        if setting.isdigit():
            b = int(setting)
            answers[k, v, b] = int(hit)
            if k:
                direct = books[f"0/{j}/{setting}"]
                for u in (*tree, w, clock):
                    assert pages.get(str(u)) == direct.get(str(u))
                suffix_comparisons += 1
    table = {
        (k, a, b): sum(answers[k, v, b] for v in stars[a])
        for k in range(5)
        for a in range(12)
        for b in range(12)
    }
    for b in range(12):
        assert table[0, b, b] == 6 and table[0, opposite[b], b] == 0
    assert all(
        n == len({powers[k][v] for v in stars[a]} & stars[b])
        for (k, a, b), n in table.items()
    )
    # Any two sharp sectors have a binary aperture that separates them
    # perfectly. A mode-only model therefore needs mutually orthogonal supports.
    signatures = [tuple(answers[0, v, b] for b in range(12)) for v in range(12)]
    assert len(set(signatures)) == 12
    assert all(signatures[a] != signatures[b] for a in range(12) for b in range(a))
    axes = [v for v in range(12) if v < opposite[v]]

    def sign(a, b):
        return 0 if a == b else 1 if b in stars[a] else -1

    S = [[sign(a, b) for b in axes] for a in axes]
    assert len(axes) == 6
    assert [
        [sum(S[i][k] * S[k][j] for k in range(6)) for j in range(6)] for i in range(6)
    ] == [[5 * int(i == j) for j in range(6)] for i in range(6)]
    assert all(
        2 * F(table[0, a, b], 6) - 1 == (1 if a == b else F(sign(a, b), 3))
        for a in axes
        for b in axes
    )
    # The two Gram matrices I +/- S/sqrt(5) are PSD, rank three, with
    # unit diagonal. Their mixed coefficient must be 1/3.
    assert sum(S[i][i] for i in range(6)) == 0
    weight = (1 + sqrt(5) / 3) / 2
    assert abs((2 * weight - 1) / sqrt(5) - 1 / 3) < 1e-15
    for (k, a, b), hits in table.items():
        p = powers[k][a]
        if p == b or opposite[p] == b:
            assert hits == 6 * int(p == b)
            continue
        cosine = sign(p, b) / sqrt(5)
        direct_frame, alternate_frame = (1 + cosine) / 2, (1 - cosine) / 2
        assert abs(weight * direct_frame + (1 - weight) * alternate_frame - hits / 6) < 1e-15
    sequence = [table[k, 1, 1] for k in range(5)]
    assert sequence == [6, 4, 2, 2, 4] and suffix_comparisons == 576
    return dict(
        detector=w,
        sciencePayer=y,
        clockPayer=clock,
        rotation=list(r),
        calibration=[6, 0],
        heldHitsOfSix=sequence[1:],
        matchedDirectSuffixes=suffix_comparisons,
        nativeExposures=len(books),
        sharpSectorSignatures=len(set(signatures)),
        axes=axes,
        signs=S,
        fixedQubitMinimumMaximumProbabilityError=(1 / sqrt(5) - 1 / 3) / 2,
        lowerBoundWithImperfectDirectStandards=sqrt(3) * (1 - sqrt(5) / 3) / 12,
        pooledFrameMixtureWeight=weight,
    )


if __name__ == "__main__":
    text = json.dumps(run(), indent=2, sort_keys=True) + "\n"
    path = HERE / "readings.json"
    if sys.argv[1:] == ["--record"]:
        path.write_text(text)
    assert path.read_text() == text
    print("All turn, clock, work and dimension comparisons verified.")
