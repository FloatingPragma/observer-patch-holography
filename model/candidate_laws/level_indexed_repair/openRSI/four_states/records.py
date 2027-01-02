"""Read P's answers directly and test the four-state bound on fixed words."""

from gzip import decompress
from hashlib import sha256
from json import loads
from pathlib import Path
from fractions import Fraction as Q
from runpy import run_path

HERE = Path(__file__).resolve().parent
dc = run_path(str(HERE / "analytic.py"))["dc"]
SOURCE = (
    HERE.parents[1]
    / "experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/two_returns/books.json.gz"
)
DIGEST = "f9e2f99c56551fe117744ebf8a60c8326e8474ee79156c7ddf73e5b089b29773"
SLOW = "10010100"
FAST = "1110"
BOUND = Q(4, 11)


def rotations(word):
    return [word[i:] + word[:i] for i in range(len(word))]


def cuts(word):
    begin = 0
    ends = []
    for i in range(1, len(word) + 1):
        if dc(word[begin:i]) > 4:
            ends.append(i)
            begin = i
    return ends


def continuation():
    # The first-difference rule alone excludes every owner assignment on both ends.
    proof = run_path(str(HERE / "analytic.py"))
    a, b, c, d = "010100100", "0100100101", "00100101", "0100101"
    assert not list(proof["assignments"](a)) and not list(proof["assignments"](b))

    def clique(word, positions):
        # Every two vertices must have different maximizing states.
        for i in positions:
            for j in positions:
                if i < j:
                    r = proof["conflict"](word, i, j)
                    assert r is not None and r < j - i

    clique(a, (0, 1, 5, 6, 7))
    clique(b, (0, 1, 2, 6, 7))
    for vertices in ((0, 2, 5, 6), (2, 3, 5, 6), (0, 2, 4, 5), (1, 2, 3, 5)):
        clique(c, vertices)
    assert [dc(v) for v in (a, b, c, d)] == [5, 8, 6, 5]
    assert {g[:6] for g in proof["assignments"](c)} == {(0, 1, 2, 0, 1, 3)}
    assert [c[i:] for i in (1, 4)] == ["01" + c[i:] for i in (3, 6)]
    for i in (0, 2, 5):
        assert all(proof["conflict"](c, i, j) is not None for j in (3, 6))
    # Every schedule fits within 57 letters of the corresponding rotation.
    bound = Q(1, 1296)
    for j, w in enumerate(rotations(SLOW)):
        trial = (w * 8)[:57]
        assert dc(trial) == dc(w * 8) == dc(trial[:16]) == dc(trial[16:32]) == 8
        for size in range(1, 8):
            count = (8 + size - 1) // size
            assert sum((i - 7) % size == 0 for i in range(8)) == count
            p = Q(1, count)
            assert p * p <= p * (1 - p) ** (count - 1)
        if j <= 2:
            start = 2 - j
            target = a + "1" + b + c * 4
            cost = Q(1, 4) ** 2 * Q(1, 3) ** 4
        elif j <= 4:
            start = 4 - j
            target = b + c * 4 + "0010" + a
            cost = Q(1, 4) ** 2 * Q(1, 3) ** 4
        elif j <= 6:
            start = 6 - j
            target = c * 7
            cost = Q(1, 3) ** 7
        else:
            start = 0
            target = d + c * 6
            cost = BOUND * Q(1, 3) ** 6
        assert trial[start:].startswith(target)
        assert cost <= bound < BOUND**7
    return bound


def check():
    raw = decompress(SOURCE.read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    placements = loads(raw)
    assert [item["sites"] for item in placements] == [
        [662994, 662999, 663006, 662829, 662830, 663005, 662980],
        [1728332, 1728345, 1727676, 1728335, 1728330, 1727667, 1727670],
    ]
    trained = {w[:7]: w * 8 for w in rotations(SLOW)}
    assert len(trained) == 8
    assert [len(cuts(w[7:])) for w in trained.values()] == [7, 7, 7, 7, 6, 6, 7, 7]
    for index, lab in enumerate(placements):
        p, h, _, s, _, f, _ = lab["sites"]
        incoming = lab["chart"][str(p)][1]
        assert set(incoming) == {h, s, f}
        assert set(lab["runs"]) == {"free", "F", "Y"}
        for label, branch in lab["runs"].items():
            book = bytes.fromhex(branch["words"][str(p)])
            before, *turns = book.split(bytes(range(3)))
            assert not before and len(turns) > 88
            for t in turns[:88]:
                assert all(3 <= x <= 5 for x in t)
                assert t.count(3 + incoming.index(h)) == 1

            def answers(peer):
                a = [t.count(3 + incoming.index(peer)) for t in turns[24:88]]
                assert set(a) == {0, 1}
                return "".join(map(str, a))

            slow, fast = answers(s), answers(f)
            assert slow == trained[slow[:7]] == rotations(SLOW)[-index] * 8
            assert dc(slow) == 8 and dc(slow[:8]) == 5
            assert cuts(slow[7:]) == (
                [7, 15, 23, 31, 39, 47, 55]
                if not index
                else [8, 16, 24, 32, 40, 48, 56]
            )
            assert dc(slow[2:8]) == 5 if index == 0 else dc(slow[:7]) == 5
            assert all(
                (slow[i : i + 6] == "010100") == (index == 0) for i in range(2, 64, 8)
            )
            phase = ({"free": 0, "F": 1, "Y": 3}[label] - index) % 4
            assert fast == rotations(FAST)[phase] * 16 and dc(fast) == 4
            print(p, label, "first eight S and F answers", slow[:8], fast[:8])
    print(
        "Four-state ceilings for each fixed S word",
        BOUND**8,
        "and using seven disjoint factors after calibration",
        BOUND**7,
    )
    print("Conditional ceiling with any of the eight phases", continuation())


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
