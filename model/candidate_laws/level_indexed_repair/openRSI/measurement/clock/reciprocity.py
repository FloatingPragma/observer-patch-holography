"""Reciprocal endpoint counts on one F book and measured three-receipt products."""

from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, groupby, product
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
LAW = HERE.parents[2]
PEER = LAW / (
    "experiments/particle_identification/joint/field_probe_x/reversible_command/"
    "continuation/lattice/same_clock/peer"
)
BALANCE = PEER / "choice/trine/quarter/joint_answers/balance"
ORIENT = run_path(str(BALANCE / "orientations.py"))
B, SRC = ORIENT["B"], ORIENT["J"]["SRC"]
V, SHARP = ORIENT["SPLITS"], (0, 1, 2, 4, 7)
TURN = {1: 5, 5: 6, 6: 2, 2: 1, 7: 7}
CYCLE = {0: 0, 1: 4, 4: 2, 2: 7, 7: 1}
sign = B["sign"]


def observed():
    """Compare the same writer input on copies. All eight orientations must work."""
    old = SRC["A"]["archive"]()
    new = SRC["archive"](BALANCE / "books.json.gz", ORIENT["V"]["DIGEST"])
    assert [lab["root"] for lab in old] == [1028, 32674306, 32674306]
    for lab, saved in zip(old, new, strict=True):
        table = ORIENT["read"](lab, saved)
        effects = {}
        for name in ORIENT["SETTINGS"]:
            row = {}
            for v in V:
                answers = {
                    sign(table[name, v, x]) * sign(table["S0", v, x]) for x in range(8)
                }
                assert len(answers) == 1
                row[v] = answers.pop()
                if name[0] in "ST":
                    split = v if name[0] == "S" else TURN[v]
                    assert row[v] == sign(int(name[1]) & split)
            effects[name] = row
        assert [
            s for s in range(8) if effects["S" + str(s)] == effects["T" + str(s)]
        ] == [0, 3]
        assert [effects["G010"][v] for v in V] == [1, 1, -1, 1, 1]
        yield effects


def release():
    """Find E by F's local imbalance, before checking which program was used."""
    for label, digest in SRC["DIGESTS"].items():
        for lab in SRC["archive"](SRC["HERE"] / (label + ".json.gz"), digest):
            sites = lab["sites"]
            p, _, d, _, _, f, y = sites
            chart = {int(k): v for k, v in lab["chart"].items()}
            for key, run in lab["runs"].items():
                words = run["words"]
                local = bytes.fromhex(words[str(f)])
                _, pay = SRC["ORBIT"]["read_f"](local, chart[f], p, d, y)
                assert pay == SRC["ORBIT"]["payees"](words, chart, sites)
                r, lag, _, code, _ = SRC["M"]["read"](local, chart[f][0], y)
                size = [len(tuple(g)) for _, g in groupby(local, lambda k: k >= 3)]
                surplus = [
                    (i, size[2 * i - 1] - size[2 * i - 2])
                    for i in range(37, 104)
                    if size[2 * i - 1] != size[2 * i - 2]
                ]
                if not surplus:
                    assert key[2:] == "free"
                    yield f, None, None, None
                    continue
                ((e, change),) = surplus
                assert change == 1 and key[2:] != "free"
                assert e - 28 >= 37 and e + 14 + lag <= 103
                # The deposit date checks the marker. It does not define it.
                mode = key[2:] if label == "books" else "four"
                steps = SRC["M"]["SETTINGS"][mode][2]
                g = r + 20 + 9 * (steps - 1) + 2
                yield f, e, e - g, lambda j, code=code, e=e: code(e + j)


def endpoint(codes, i, effects):
    """Compare each pair of dates once and keep both ends across the cut."""
    source = effects["S" + str(i)]

    def same(v):
        return source[v] == effects["S3"][v]

    return Counter(
        v for a, b in combinations(codes, 2) if same(a) != same(b) for v in (a, b)
    )


def reading(weights, i, name, effects):
    source = effects["S" + str(i)]
    return Q(
        sum(m for v, m in weights.items() if source[v] == effects[name][v]),
        weights.total(),
    )


def matrix(codes, effects):
    return {
        (i, j): reading(endpoint(codes, i, effects), i, "S" + str(j), effects)
        for i, j in product(SHARP, repeat=2)
    }


def detector(codes, effects):
    assert sorted(codes) == [1, 2, 5, 6, 7, 7]
    state = B["STATES"]
    for i in SHARP:
        weights = endpoint(codes, i, effects)
        assert weights.total() == 16
        signed = tuple(weights[v] * effects["S" + str(i)][v] for v in V)
        assert signed == tuple(2 * B["dot"](row, state[i]) for row in B["G"])
        for name, g in effects.items():
            got = reading(weights, i, name, effects)
            direction = B["image"](tuple(g[v] for v in V))
            assert got == Q(1, 2) + Q(B["dot"](state[i], direction), 16)
            if name[0] in "ST" and int(name[1]) in SHARP:
                target = int(name[1])
                start = CYCLE[i] if name[0] == "T" else i
                z, x, y = state[start]
                a, b, c = state[target]
                assert got == Q(1 + z * a + Q(x * b + y * c, 3), 2)
        assert reading(weights, i, "S3", effects) == Q(1, 2)
        assert reading(weights, i, "S5", effects) == reading(weights, i, "S6", effects)
    return [
        16 * reading(endpoint(codes, i, effects), i, "G010", effects) for i in SHARP
    ]


def controls(effects):
    # Reuse contacts with a changed census. Reciprocity alone misses this error.
    for counts, num in [((3, 1, 1, 3, 4), 7), ((1, 3, 3, 1, 4), 13)]:
        codes = [v for v, n in zip(V, counts, strict=True) for _ in range(n)]
        mat = matrix(codes, effects)
        assert all(mat[i, j] == mat[j, i] for i, j in mat)
        assert mat[0, 1] == Q(1, 4) and mat[1, 4] == Q(num, 16)
        z = endpoint(codes, 0, effects)
        assert reading(z, 0, "S5", effects) != reading(z, 0, "S6", effects)
        assert mat[1, 4] == Q(13, 4) - 3 * reading(z, 0, "G010", effects)


def check():
    panels = list(observed())
    assert panels[0] == panels[1] == panels[2]
    effects = panels[0]
    arrivals, timing, signatures = Counter(), Counter(), set()
    for f, e, delay, code in release():
        arrivals[f, delay] += 1
        if e is None:
            continue
        before = tuple(map(code, range(-26, -2)))
        after = tuple(map(code, range(3, 15)))
        assert all(TURN[a] == b for a, b in zip(before, before[1:]))
        assert set(before) == {1, 2, 5, 6} and set(after) == {7}
        for k in range(6):
            contacts = before[4 * k : 4 * k + 4] + after[2 * k : 2 * k + 2]
            signatures.add(contacts)
            assert sorted(contacts) == [1, 2, 5, 6, 7, 7]
        # Last rotation, one or three fixed contacts from the very same book.
        for m in (1, 3):
            data = before[-4:] + after[:m]
            assert reading(endpoint(data, 0, effects), 0, "S1", effects) == Q(1, 4)
            assert reading(endpoint(data, 1, effects), 1, "S0", effects) == Q(1, 2 + m)
        shifted = before[1:] + (code(-2),) + after
        weights = Counter(shifted)
        forward = reading(endpoint(shifted, 0, effects), 0, "S1", effects)
        reverse = reading(endpoint(shifted, 1, effects), 1, "S0", effects)
        if weights[7] == 13:
            assert tuple(weights[v] for v in V) == (6, 6, 6, 5, 13)
            assert (forward, reverse) == (Q(11, 46), Q(11, 48))
        else:
            assert forward == reverse == Q(1, 4)
        timing[forward, reverse] += 1
    assert arrivals == {
        (f, d): n for f in (663005, 1727667) for d, n in ((None, 16), (1, 104), (2, 24))
    }
    assert timing == {(Q(1, 4), Q(1, 4)): 208, (Q(11, 46), Q(11, 48)): 48}
    assert len(signatures) == 4
    for panel, codes in product(panels, sorted(signatures)):
        hits = detector(codes, panel)
        assert hits == [14, 8, 2, 8, 2]
    controls(effects)
    print("F, offset after grant, releases", dict(arrivals))
    print("Shifted earlier block by +1", dict(timing))
    print("G010 agreements in 16 for Z,L,R,M,N", list(map(int, hits)))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
