"""Compare the registered finite turns with the proposed electric half-turn."""
from collections import Counter
import gzip
import json
from pathlib import Path
from runpy import run_path

TURNS = Path(__file__).resolve().parents[1]
lab = run_path(str(TURNS / "harmonics.py"))


def divide(pair, divisor):
    assert all(value % divisor == 0 for value in pair)
    return tuple(value // divisor for value in pair)


def square(pair):
    # (a + b phi)^2, using phi^2 = 1 + phi.
    a, b = pair
    return a*a + b*b, 2*a*b + b*b


def check():
    with gzip.open(TURNS / "books.json.gz") as stream:
        books = json.load(stream)
    charts = [lab["enrol"](mount) for mount in books.values()]
    frames = charts[0]
    assert all(chart == frames for chart in charts)
    ports, squares = lab["classify"](set(frames))
    kernel, scale = lab["missing"](frames, ports, squares)

    def trace(g):
        return divide(tuple(120 * x for x in kernel[lab["inverse"](g)]), scale)

    # The filter retains one constant, three triplets and two doublets.
    # The measured central operation reverses the odd doublets.
    values = {}
    for g in frames:
        a, b = trace(g)
        c, d = trace(lab["mul"](lab["Z"], g))
        values[g] = divide((a+c-2, b+d), 6), divide((a-c, b-d), 4)

    counts = Counter((square(t), square(w)) for t, w in values.values())
    assert sum(counts.values()) == 120
    assert counts == {
        ((9, 0), (4, 0)): 2,
        ((1, 0), (0, 0)): 30,
        ((0, 0), (1, 0)): 40,
        ((1, 1), (2, -1)): 24,
        ((2, -1), (1, 1)): 24,
    }
    assert values[lab["ONE"]] == ((3, 0), (2, 0))
    assert values[lab["Z"]] == ((3, 0), (-2, 0))
    assert {g for g, (t, w) in values.items() if square(t) == (9, 0)} == {lab["ONE"], lab["Z"]}

    # Two actual Level 3 programmes whose equal-weight average would pass
    # the two sector-mean checks. Decode the terminal records independently.
    with gzip.open(TURNS / "returns.json.gz") as stream:
        trials = json.load(stream)
    detector = run_path(str(TURNS / "three_read.py"))["panel"]
    for side in (0, 1):
        def observed(word):
            case = trials["offsets"]["00"][word]
            return detector(trials["mount"], case["books"], side)
        for start in range(5):
            word = "A"*start
            opening = observed(word)
            flipped = observed(word + "BAB"*3)
            assert flipped != opening and flipped == observed(word + "AAABAB"*2)
            assert observed(word + "BAB"*6) == opening == observed(word + "AAABAB"*4)
            if start == 0:
                assert (opening, flipped) == ((4, 0, 1), (4, 4, 7))
    print("120 deterministic turns. A blank weak trace forces colour visibility 1/3 (30 turns).")
    print("Full colour visibility occurs only on identity and the central sign (2 turns).")
    print("Both Level 3 panels identify the same two central programmes and their returns from 5 openings.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions to check the receipts.")
    check()
