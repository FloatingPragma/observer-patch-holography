"""Compile a supplied frame convention. Detect the odd response in comparisons."""

from itertools import product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
TURNS = HERE.parent / "turns"
VECTORS = list(product(range(5), repeat=2))[1:]


def lift_moves():
    cover = run_path(str(TURNS / "cover.py"))
    moves = cover["LIFTS"]
    a = moves["A"]
    b = cover["mul"](moves["B"], cover["MINUS"])

    def move(m):
        return tuple(VECTORS.index(((i*m[0]+j*m[2]) % 5, (i*m[1]+j*m[3]) % 5))
                     for i, j in VECTORS)

    return move(a), move(b)


def apply(word, x, y):
    p = tuple(range(24))
    for c in word:
        step = {"X": x, "Y": y}[c]
        p = tuple(step[i] for i in p)
    return p


def compile_moves(x, y):
    # Build words for all unordered exchanges by conjugation. Prefer shorter
    # positive words. X^3 and Y^60 are identities on these 24 answers.
    identity = tuple(range(24))
    assert apply("XXX", x, y) == apply("Y"*60, x, y) == identity
    swaps = {(8, 13): "XY"*57}
    queue = list(swaps)
    for i, j in queue:
        for c, inverse, step in (("X", "XX", x), ("Y", "Y"*59, y)):
            key = tuple(sorted((step[i], step[j])))
            word = inverse + swaps[i, j] + c
            if key not in swaps or len(word) < len(swaps[key]):
                swaps[key] = word
                queue.append(key)
    assert len(swaps) == 276
    for (i, j), w in swaps.items():
        assert apply(w, x, y) == tuple({i: j, j: i}.get(k, k) for k in identity)

    def programme(target):
        current = list(identity)
        parts = []
        for i, dest in enumerate(target):
            if current[i] != dest:
                j = current.index(dest)
                parts.append(swaps[tuple(sorted((current[i], dest)))])
                current[i], current[j] = current[j], current[i]
        word = "".join(parts)
        assert apply(word, x, y) == target
        return word

    return tuple(programme(m) for m in lift_moves())


def short_control(moves):
    # Test every relabelling via necessary cycle types and commutation.
    choose = run_path(str(TURNS / "choose.py"))
    pairs = choose["main"]()
    then = choose["then"]

    def shape(p):
        return sorted(map(len, choose["cycles"](p)))

    def fifth(b):
        bb = then(b, b)
        return then(then(bb, bb), b)

    a, b = moves
    left = [p for p in pairs if shape(p) == shape(a)]
    right = [p for p in pairs if shape(p) == shape(b)]
    assert (len(left), len(right)) == (24, 264)
    central = {fifth(p) for p in right}
    assert then(a, fifth(b)) == then(fifth(b), a)
    assert all(then(p, z) != then(z, p) for p in left for z in central)


def compare(x, y, panels):
    # The 120 vertices and the two edges out of each come from older books.
    # Neither the chamber label order nor the encoding below comes from those books.
    timing = run_path(str(HERE / "timing.py"))
    coincidence = run_path(str(TURNS / "coincidence.py"))
    frame = timing["load"]("three")
    _, edges = timing["actions"]()
    programmes = compile_moves(x, y)
    assert tuple(map(len, programmes)) == (6246, 9111)
    moves = [apply(w, x, y) for w in programmes]
    short_control(moves)
    keys = {0: (VECTORS.index((1, 0)), VECTORS.index((0, 1)))}
    queue = [0]
    for k in queue:
        for edge, move in zip(edges, moves, strict=True):
            target = edge[k]
            answer = tuple(move[i] for i in keys[k])
            if target not in keys:
                queue.append(target)
            assert keys.setdefault(target, answer) == answer
    pairs = [keys[i] for i in range(120)]
    assert set(pairs) == {(i, j) for i, (a, b) in enumerate(VECTORS)
                          for j, (c, d) in enumerate(VECTORS) if (a*d-b*c) % 5 == 1}
    negative = [VECTORS.index((-a % 5, -b % 5)) for a, b in VECTORS]
    assert [sum((step[i], step[j]) in keys.values() for i, j in pairs)
            for step in (x, y)] == [18, 31]
    for side, survey in enumerate(panels):
        _, rows, z = coincidence["graph"](frame, side)
        assert [pairs[k] for k in z] == [(negative[i], negative[j]) for i, j in pairs]

        def odd(values):
            return coincidence["project"](values, rows, z)

        for column in (0, 1):
            for answer in range(24):
                assert set(odd([p[column] == answer for p in pairs])) == {(0, 0)}
        raw = [[survey[i][k] == survey[j][k] for i, j in pairs] for k in range(6)]
        channels = [odd(v) for v in raw]
        counts = ([67, 25, 67, 71, 67, 82], [9, 104, 67, 21, 69, 65])
        assert [len(set(v)) for v in channels] == counts[side]
        assert len(set(zip(channels[1], channels[2], strict=True))) == 120
        assert len(set(zip(raw[1], raw[2], strict=True))) <= 4
    print("Both one-row projections vanish. Two filtered coincidences separate 120 frames.")
