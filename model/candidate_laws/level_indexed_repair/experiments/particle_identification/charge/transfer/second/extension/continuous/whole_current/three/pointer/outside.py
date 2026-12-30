"""Infer a hidden position from the seven exterior books alone."""

from itertools import combinations
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
r = run_path(str(HERE / "read.py"))
p = r["past"]
PATH, GAIN, chart = r["PATH"], r["GAIN"], r["chart"]
EDGE = sorted(r["outside"])
dial = r["calibration"]()


def plus(x, y):
    return tuple(a + b for a, b in zip(x, y, strict=True))


def minus(x, y):
    return tuple(a - b for a, b in zip(x, y, strict=True))


def multiple(n, x):
    return tuple(n * a for a in x)


def exit_for(state, j):
    hands = {u: chart(u).index(v) for u, v in zip(PATH, state, strict=True)}
    u = PATH[j]
    while u in hands:
        hands[u] = (hands[u] + 1) % 3
        u = chart(u)[hands[u]]
    assert u in EDGE
    return tuple(int(v == u) for v in EDGE)


zero = (0,) * 7
prefix = [zero]
for state, a in sorted(dial.items(), key=lambda x: x[1]):
    assert a == len(prefix) - 1
    prefix.append(plus(prefix[-1], exit_for(state, 0)))
assert prefix[-1] == (3, 55, 21, 1, 8, 1, 55)


def total(t):
    return plus(prefix[t % 144], multiple(t // 144, prefix[-1]))


def arc(a, d):
    return minus(total(a + d), prefix[a])


fixed = []
for j, g in enumerate(GAIN):
    constants = {minus(exit_for(s, j), arc(a, g)) for s, a in dial.items()}
    assert len(constants) == 1
    fixed.append(constants.pop())


def distinctions():
    # Bit k in a row means that the two starts indexed by k still agree.
    pairs = list(combinations(range(144), 2))
    parity = sum(1 << k for k, (a, b) in enumerate(pairs) if (a - b) % 2)
    classes = {}
    for shift in range(144):
        label = [arc(a, shift) for a in range(144)]
        classes[shift] = sum(
            1 << k for k, (a, b) in enumerate(pairs) if label[a] == label[b]
        )
    assert all(classes[a] & classes[b] & parity for a, b in combinations(range(144), 2))

    def unresolved(a, b, c):
        return classes[a] & classes[b] & classes[c]

    assert not unresolved(4, 8, 76) & parity
    assert not unresolved(16, 43, 61)
    return "Two fixed offsets cannot resolve parity. Three can resolve every position."


def boundary(books, reverse):
    assert set(books) == set(EDGE)
    income = r["income"]({str(u): v for u, v in books.items()})
    exits = tuple(
        sum(
            k >= 3 and p["incoming"](u, reverse)[k - 3] in PATH
            for k in bytes.fromhex(books[u])
        )
        for u in EDGE
    )
    return tuple(income[u] for u in PATH), exits


def decode(steps, reverse):
    # No unknown preparation, interior reports or true label enter here.
    choices = set(range(144))
    shift = 0
    out = zero
    result = []
    for books in steps:
        n, exits = boundary(books, reverse)
        assert sum(n) == sum(exits)
        out = plus(out, exits)
        for count, g, c in zip(n, GAIN, fixed, strict=True):
            shift += count * g
            out = minus(out, multiple(count, c))
        choices = {a for a in choices if arc(a, shift) == out}
        assert choices
        result.append(sorted(choices))
    return result


def external(books):
    return {u: books.get(str(u), "") for u in EDGE}


def invert(start, finish, incoming, outgoing):
    # Find complete turns by subtracting the partial turn between two
    # externally read positions from one measured exit count per worker.
    inverse = {n: s for s, n in dial.items()}
    opening = inverse[start]
    closing = inverse[finish]
    balance = dict(zip(PATH, (-k for k in incoming), strict=True))
    observed = dict(zip(EDGE, outgoing, strict=True))
    for u, v, w in zip(PATH, opening, closing, strict=True):
        doors = chart(u)
        h = doors.index(v)
        partial = [doors[(h + j + 1) % 3] for j in range((doors.index(w) - h) % 3)]
        turns = {observed[k] - partial.count(k) for k in doors if k in observed}
        (whole,) = turns
        assert whole >= 0
        for k in doors:
            count = whole + partial.count(k)
            balance[u] += count
            if k in balance:
                balance[k] -= count
    assert min(balance.values()) >= 0
    return tuple(balance.values())


def main():
    print(distinctions())
    load = r["load"]
    data = load(HERE / "exterior.json.gz")
    prior = load(HERE / "parts.json.gz")
    plans = run_path(str(HERE / "parts.py"))["programs"]
    assert data.keys() == prior.keys() and len(data) == 4
    for mode, cases in data.items():
        assert cases.keys() == plans.keys() and len(cases) == 25
        reverse = mode == "opposite"
        panel = {}
        for key, steps in cases.items():
            assert len(steps) == 13
            candidates = decode([external(b) for b in steps], reverse)
            assert len(candidates[-1]) == 1
            position = candidates[-1][0]
            first = next(i for i, c in enumerate(candidates, 1) if len(c) == 1)
            old, survey, _ = prior[mode]["rows"][key]
            n, _ = boundary(external(old), reverse)
            correction = sum(a * b for a, b in zip(n, GAIN, strict=True)) % 144
            panel[key] = (
                position,
                first,
                correction,
                n,
                boundary(external(old), reverse)[1],
            )
            # Only now unseal the calibration, interior survey and all paid words.
            assert position == r["local"](survey, dial)
            cut = p["start"](mode, prior[mode]["launch"])
            cut, _, _ = p["replay"](cut, plans[key], old, reverse)
            for books in steps:
                cut, _, _ = p["replay"](cut, {32674325: 1}, books, reverse)
            if mode == "pulse" and key == "u0":
                assert candidates[-2:] == [[98, 100], [100]]
        reference = panel["blank"][0]
        for k, (position, first, adjustment, n, outward) in panel.items():
            retrieved = invert(reference, position, n, outward)
            assert retrieved == tuple(plans[k].get(u, 0) for u in PATH)
            assert (position - reference - adjustment) % 144 == r["reading"](plans[k])
        assert max(b for a, b, c, _, _ in panel.values()) == 13
        pairs = [panel[f"ud{i}"][:3] for i in range(3)]
        assert pairs == [(97, 4, 73), (94, 7, 118), (87, 3, 15)]
        print(
            mode,
            "Recovered 25 five-inlet counts. Positions, inquiries and corrections",
            pairs,
        )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
