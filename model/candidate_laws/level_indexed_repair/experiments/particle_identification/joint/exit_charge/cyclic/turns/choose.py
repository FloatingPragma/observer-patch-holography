"""Reproduce the two-drive selection from the old isolated releases alone."""

from collections import defaultdict
from itertools import combinations
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent


def then(x, y):
    return tuple(y[i] for i in x)


def cycles(p):
    remaining = set(range(len(p)))
    while remaining:
        i = min(remaining)
        row = []
        while i in remaining:
            remaining.remove(i)
            row.append(i)
            i = p[i]
        yield row


def candidates(moves):
    choices = defaultdict(set)
    for p in moves:
        runs = list(cycles(p))
        for a in runs:
            if len(a) != 6:
                continue
            for b in runs:
                if len(b) == 2:
                    points = tuple(sorted(a+b))
                    x = tuple(points.index(p[i]) for i in points)
                    z = then(then(x, x), x)
                    choices[points, z].add(x)
    for (points, z), permutations in choices.items():
        for x, y in combinations(sorted(permutations), 2):
            h, k = then(x, y), then(y, x)
            if then(h, h) == z and then(h, k) == then(then(k, h), z):
                yield points, (x, y)


def main():
    old = run_path(str(HERE / "selection.py"))["PARENT"]
    data = old["load"](old["PARTICLES"] / "charge/buried_target/books.json.gz")
    doors, recurrent, advance, _ = old["calibration"](data)
    rows = sorted(recurrent)
    index = {x: i for i, x in enumerate(rows)}
    inputs = [tuple(index[advance[h, i]] for h in rows) for i in range(6)]
    answers = [index[h] for h in rows if all(doors[i][h[i]-1] == i+6 for i in (0, 1, 3))]
    assert len(answers) == 24
    translations = [tuple(range(len(rows)))]
    seen = set(translations)
    for p in translations:
        for x in inputs:
            step = then(p, x)
            if step not in seen:
                translations.append(step)
                seen.add(step)
    assert len(translations) == 320

    def stop(p):
        result = {}
        for row in cycles(p):
            kept = [answers.index(i) for i in row if i in answers]
            for j, i in enumerate(kept):
                result[kept[j-1]] = i
        return tuple(result[i] for i in range(24))

    simple = {stop(p) for p in translations}
    assert len(simple) == 189 and not list(candidates(simple))
    pairs = {then(p, q) for p in simple for q in simple}
    results = list(candidates(pairs))
    assert len(pairs) == 34826 and len(results) == 64
    assert len({a for a, _ in results}) == 3

    def at(word):
        p = translations[0]
        for c in word:
            p = then(p, inputs[int(c)])
        return p

    chosen = (6, 7, 11, 12, 13, 19, 20, 21)
    moves = run_path(str(HERE / "release_read.py"))
    for j, header in enumerate(moves["OPEN"]):
        assert at(header[1])[index[(2,)*6]] == answers[chosen[j]]
    for c, a, b in (("U", "5", "00145"), ("V", "04", "2234")):
        p = then(stop(at(a)), stop(at(b)))
        assert tuple(chosen.index(p[i]) for i in chosen) == moves["MOVES"][c]
    assert (chosen, tuple(sorted(moves["MOVES"].values()))) in results
    print("Selected from 64 pairs on three eight-answer sets. No single-group pair.")
    return pairs


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
