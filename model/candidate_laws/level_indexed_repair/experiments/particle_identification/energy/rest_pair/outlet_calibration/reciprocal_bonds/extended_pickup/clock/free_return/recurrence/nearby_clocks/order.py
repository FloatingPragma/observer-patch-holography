"""Predict held cross-observer order from an early prefix and the two readings."""

from collections import Counter
from fractions import Fraction
from itertools import accumulate
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PARTICLE = run_path(str(HERE / "transfer.py"))
CLOCK = PARTICLE["CLOCK"]
K = Fraction(6, 5)


def initial_alignment(early_a, early_b, prefix):
    """Open interval for the relative origin, using only revealed comparisons."""
    lo, hi = [], []
    position = {event: t for t, event in enumerate(prefix)}
    for i, a in enumerate(early_a):
        for j, b in enumerate(early_b):
            (lo if position[0, i] < position[1, j] else hi).append(a - K * b)
    return max(lo) if lo else None, min(hi) if hi else None


def prediction(a, b, lo, hi):
    threshold = a - K * b
    if lo is not None and threshold <= lo:
        return 0
    if hi is not None and threshold >= hi:
        return 1
    return None


def test(initial_marks, advances, example=None):
    marks_a, marks_b = initial_marks
    a, b = [list(accumulate(seq, initial=0)) for seq in advances]
    cut = max(marks_a[1], marks_b[1])
    prefix = sorted(
        (t, (home, i))
        for home, times in enumerate(initial_marks)
        for i, t in enumerate(times)
        if t <= cut
    )
    na, nb = (sum(t <= cut for t in m) for m in initial_marks)
    result = Counter(flights=1)
    lo, hi = initial_alignment(a[:na], b[:nb], [e for _, e in prefix])
    deferred = [(i, j) for i in range(na, 4) for j in range(nb, 4)]
    if not deferred:
        result["no_later_pair"] += 1
    if lo is not None and hi is not None and lo >= hi:
        result["rejected_flights"] += 1
        result["ungraded_pairs"] += len(deferred)
        return result
    assert min(v for group in advances for v in group) > 0
    for i, j in deferred:
        seen = prediction(a[i], b[j], lo, hi)
        actual = int(marks_b[j] < marks_a[i])
        category = (
            "unresolved" if seen is None else "correct" if seen == actual else "wrong"
        )
        result[category] += 1
        if example is not None and seen is not None and not example:
            example.extend(
                (i + 1, j + 1, lo, hi, a[i], b[j], seen, marks_a[i], marks_b[j])
            )
    return result


def gravity():
    m = CLOCK["FLIGHT"]
    load = m["load"]
    base = CLOCK["GRAVITY"]
    original, older, held = [
        load(p)
        for p in (
            base.parent / "books.json.gz",
            base / "books.json.gz",
            HERE / "holdout.json.gz",
        )
    ]
    _, _, roster, sink, _ = m["P"]["PRIOR"]["input_opening"]()
    for extra in (original["enrolled"], older["roster"], held["roster"]):
        for u, row in extra.items():
            site = int(u)
            assert site not in roster or roster[site] == row
            roster[site] = row
    route = m["BASE"]["P"]["FREE_READ"]["recorded_route"]
    sources = [
        [
            (key, int(buyer), record)
            for key, cases in older["flights"].items()
            for buyer, record in cases.items()
        ],
        [
            (key, int(buyer), rec["paid"])
            for key, case in held["cases"].items()
            for buyer, rec in case["buyers"].items()
        ],
    ]
    for label, collection in zip(("original", "new funding"), sources, strict=True):
        result = Counter()
        example = []
        for key, buyer, tape in collection:
            path, _ = route(buyer, tape, roster, sink)
            measured = PARTICLE["compare"](roster, path, 5, 7)
            if measured is not None:
                was_empty = not example
                result.update(test(*measured[:2], example=example))
                if was_empty and example:
                    print("First resolved pair", label, key, buyer, example)
        yield result


def main():
    if not __debug__:
        raise SystemExit("Enable assertions.")
    old, held = gravity()
    assert old["flights"] == 22 and held["flights"] == 25
    _, _, all_cases, capture = PARTICLE["main"]()
    complete = Counter()
    for marks, phases, _ in all_cases.values():
        complete.update(test(marks, phases))
    assert old == Counter(flights=22, correct=15, unresolved=17, no_later_pair=9)
    assert held == Counter(flights=25, correct=11, unresolved=25, no_later_pair=12)
    assert complete == Counter(
        flights=380,
        correct=545,
        unresolved=185,
        wrong=76,
        rejected_flights=65,
        ungraded_pairs=140,
        no_later_pair=45,
    )
    for title, counts in [
        ("Existing regional flights", old),
        ("Held regional flights", held),
        ("Original capture", test(*capture[:2])),
        ("Complete spheres", complete),
    ]:
        print(title, dict(counts))


if __name__ == "__main__":
    main()
