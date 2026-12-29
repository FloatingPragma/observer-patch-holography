"""Read oriented local words without the service cuts or launch labels."""

from collections import Counter
from pathlib import Path
from runpy import run_path


read = run_path(str(Path(__file__).resolve().with_name("read.py")))
line = read["line"]


def first_change(mode, word):
    """Return sign and ordinal of the disturbed pair. Require a closing issue."""
    xs = list(read["groups"](word))
    base = ("12", "0") if mode == "B" else ("02", "1")
    n = 1
    while tuple(xs[:2]) == base:
        n += 1
        xs = xs[2:]
    if mode == "B":
        token = {("12", "01"): "+", ("1", "2"): "-"}.get(tuple(xs[:2]))
    else:
        token = {("02", "12", "0"): "+", ("02", "12", "01"): "-"}.get(tuple(xs[:3]))
    return (token, n) if token else None


def follow_up(word):
    """Retrospective extra group to test the false alarms in A."""
    result = first_change("A", word)
    if not result:
        return None
    token, n = result
    groups = list(read["groups"](word))
    if len(groups) < 2 * n + 2:
        return "short"
    return "confirmed" if groups[2 * n + 1] == ("1" if token == "+" else "02") else "different"


def echo(origin, peer):
    """Match both directions on side 0 by ordinal. Count positive local returns."""
    def indices(w, k):
        return [i for i, x in enumerate(w) if x == k]

    send, take = indices(origin, 0), indices(origin, 3)
    accept, reply = indices(peer, 3), indices(peer, 0)
    assert len(send) == len(accept) and len(reply) == len(take)
    assert len(take) <= len(send) <= len(take) + 1
    assert min(len(take), len(send)) >= 2
    for i, end in enumerate(take):
        assert send[i] < end and accept[i] < reply[i]
        if i + 1 < len(send):
            assert end < send[i + 1] and reply[i] < accept[i + 1]
    ticks = [sum(x >= 3 for x in origin[:j + 1]) for j in take]
    assert all(b - a == 3 for a, b in zip(ticks, ticks[1:]))
    return len(ticks) - 1


def inspect():
    totals = Counter()
    for design, records in read["trials"]():
        level, rot, desc, mode, setting = design
        books = read["local_books"](design, records)
        for x, y in [((-2, 2), (-1, 2)), ((2, -2), (3, -2))]:
            totals["return intervals"] += echo(books[x], books[y])
        if setting == "blank":
            for j in range(-2, 3):
                assert first_change(mode, books[line(j)]) is None
                totals["blank"] += 1
        elif setting.startswith(("stock", "side")):
            for j in (-1, 1):
                word = books[line(j)]
                totals["controls"] += 1
                token = first_change("A", word)
                if token:
                    totals["false " + token[0]] += 1
                    totals["control " + follow_up(word)] += 1
        elif setting.startswith("meet"):
            n = int(setting[-1])
            word = books[(0, 0)]
            assert first_change(mode, word) is None
            event = list(read["groups"](word))[2 * (n - 1):2 * n]
            assert event == (["02", "2"] if mode == "A" else ["1", "12"])
            totals["changed centre"] += 1
            if n == 2:
                for j in (-1, 1):
                    sign = "+" if (j < 0) == (mode == "A") else "-"
                    assert first_change(mode, books[line(j)]) == (sign, 1)
                    totals["approach"] += 1
        elif mode == "C" and setting == "-":
            for j in (-1, 1):
                assert first_change(mode, books[line(j)]) is None
            assert list(read["groups"](books[(0, -2)]))[:2] == ["01", "012"]
            totals["bounded"] += 1
        else:
            sign = setting[-1]
            step = 1 if (sign == "+") == (mode != "B") else -1
            start = -step if setting.startswith("pass") else 0
            limit = 2 if level == 5 else 4
            for n in range(1, limit + 1):
                word = books[line(start + n * step)]
                token = first_change(mode, word)
                if token is None:
                    totals[mode + " short"] += 1
                    continue
                assert token == (sign, n)
                totals[mode + " recognized"] += 1
                if mode == "A":
                    totals["passage " + follow_up(word)] += 1
                if start and n == 1:
                    totals["same centre"] += 1
    return totals


if __name__ == "__main__":
    print(inspect())
