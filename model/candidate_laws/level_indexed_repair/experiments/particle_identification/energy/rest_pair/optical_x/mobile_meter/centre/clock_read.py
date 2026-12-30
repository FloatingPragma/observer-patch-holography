"""Cross the registered line and branch advances with the independent price."""

from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE / "read.py"))
C = run_path(str(HERE / "clocks.py"))
P, Y, R, K, T, O = (C[u] for u in ("P", "Y", "R", "K", "T", "O"))
M = A["M"]
slot = A["R"]["SLOT"]


def period_word(raw, period):
    """Use only O's own receipt slots, without the work or the shot labels."""
    signal, pilot = (bytes([slot(u, O)]) for u in (R, K))
    marks = bytes.fromhex(raw).split(pilot)
    assert len(marks) == 22 + 2 * period and not marks[-1]
    assert all(w in (b"", signal) for w in marks[:-1])
    hits = tuple(bool(x) for x in marks[21:-1])
    assert hits[:period] == hits[period:]
    word = hits[:period]
    assert sum(word) == (1 if period == 144 else 3)
    return word


def advance(first, second):
    (offset,) = [i for i in range(len(first)) if first[i:] + first[:i] == second]
    return offset


def clock(books, donor, n, period, start):
    prices, warm, probe = books
    workers = C["CIRCUITS"][period]
    assert prices == start
    hand = {int(u): j for u, (_, j) in prices.items()}
    stock = {u: prices[str(u)][0] + 1 for u in (*workers, K)}
    stock[donor] += n - 1
    pages = {}

    def send(u):
        j = hand[u]
        v = C["EDGES"][u][j]
        assert stock[u] > 1
        stock[u] -= 1
        hand[u] = (j + 1) % 3
        if v in stock:
            stock[v] += 1
        pages.setdefault(str(u), bytearray()).append(j)
        pages.setdefault(str(v), bytearray()).append(slot(u, v))

    def clear():
        while any(stock[u] > 1 for u in workers):
            for u in workers:
                while stock[u] > 1:
                    send(u)
        assert set(stock.values()) == {1}

    clear()
    assert {u: w.hex() for u, w in pages.items()} == warm
    pages.clear()
    for _ in range(21 + 2 * period):
        stock[T] += 1
        clear()
        stock[K] += 3
        for _ in range(3):
            send(K)
    assert {u: w.hex() for u, w in pages.items()} == probe
    return period_word(probe[str(O)], period)


def phases():
    """Check that the two repeating words really translate on every door setting."""
    from itertools import product

    for period, workers in C["CIRCUITS"].items():
        def step(x, u):
            d = dict(zip(workers, x, strict=True))
            while u in d:
                j = d[u]
                d[u] = (j + 1) % 3
                u = C["EDGES"][u][j]
            return tuple(d.values()), u == O

        all_doors = list(product(range(3), repeat=len(workers)))
        drive = {x: step(x, T) for x in all_doors}
        x = all_doors[0]
        for _ in range(21):
            x = drive[x][0]
        cycle = {}
        hits = []
        for i in range(period):
            cycle[x] = i
            x, bit = drive[x]
            hits.append(bit)
        assert len(cycle) == period and cycle[x] == 0
        assert advance(hits, hits) == 0
        phase = {}
        for x in all_doors:
            y = x
            for _ in range(21):
                y = drive[y][0]
            phase[x] = cycle[y]
        for x in all_doors:
            for u, gain in ((P, 8), (Y, 21 if period == 144 else 141)):
                assert (phase[step(x, u)[0]] - phase[x]) % period == gain


def fine(x):
    weight = dict(zip(A["WORK"], (41, 331, 152, 232, 55, 5, 8, 88, 329, 259), strict=True))
    units = A["C"]["UNITS"]
    return sum(weight[u] - weight.get(v, 0) for u in A["WORK"]
               for v in A["EDGES"][u][:x // units[u] % 3]) % 360


def combined(x, reference, line_advance):
    """Instrument outputs alone. No dose, entrance or branch reading."""
    return (fine(x) - fine(reference) - 50 * line_advance) % 360


def upper_bound():
    # Complete response at 216 P equals 576 Y, even on the full word space.
    states = set(A["C"]["decoder"]()[0].values())
    pay = A["C"]["pay"]

    def power(m, k):
        a = {x: x for x in states}
        while k:
            if k % 2:
                a = {x: m[y] for x, y in a.items()}
            m = {x: m[y] for x, y in m.items()}
            k //= 2
        return a

    p, y = ({x: pay(x, u)[0] for x in states} for u in (P, Y))
    assert power(p, 216) == power(y, 576)
    assert power(p, 30) == power({y[x]: p[x] for x in states}, 213)
    for x in states:
        assert combined(p[x], x, 8) == combined(y[x], x, 21) == 1
    assert (216*8 - 576*21) % 144 == (216*8 - 576*141) % 368 == 0


def table(row, original, width, menu):
    assert all(row[k] == original[k] for k in ("path", "prep", "start", "source"))
    hand = {int(u): j for u, (_, j) in row["start"].items()}
    output, absolute = {}, {}
    for cut, donor in ((8, P), (9, Y)):
        if cut == 9:
            hand[P] = (hand[P] + 1) % 3
        prices = {str(u): [int(u not in (R, K)) + int(u == donor), hand.get(u, 0)]
                  for u in C["EDGES"]}
        prices[str(C["N"])][1] = (row["path"][7][2] + 1) % 3
        batch = row["cuts"][str(cut)]
        assert set(map(int, batch)) == set(menu[donor])
        for n in menu[donor]:
            meter, *probes = batch[str(n)]
            if n in (0, 1):
                assert meter == original["cuts"][str(cut)]["stop" if n else "remove"]
            state = dict.fromkeys(hand, 1)
            state[donor] += n
            result = A["verify"](meter, width, hand.copy(), state)
            for i, (reader, _, _) in enumerate(A["READERS"]):
                assert result == A["read"](i, meter[1][str(reader)])
            price = A["C"]["value"](result)
            words = [clock(b, donor, n, period, prices)
                     for b, period in zip(probes, C["CIRCUITS"], strict=True)]
            if not n:
                base, zero, ref = words, price, result
            shifts = tuple(advance(x, y) for x, y in zip(base, words, strict=True))
            assert combined(result, ref, shifts[0]) == n % 360
            absolute[donor, n] = result, *words
            output[donor, n] = (*shifts, (price - zero) % 30)
            a, b = (8, 8) if donor == P else (21, 141)
            assert output[donor, n] == (a*n % 144, b*n % 368, 11*n % 30)
    if menu == C["BATCH"]:
        assert output[P, 3] == (24, 24, 3) and output[Y, 8] == (24, 24, 28)
        assert output[P, 414] == (0, 0, 24)
    else:
        assert output[P, 216] == output[Y, 576]
        assert absolute[P, 217] == absolute[Y, 577]
        for a, b in ((216, 576), (216, 577), (217, 576)):
            assert all(x != y for x, y in zip(absolute[P, a], absolute[Y, b], strict=True))
    return output


def compare(filename, menu):
    data = M["load"](HERE / f"{filename}.json.gz")
    original = M["load"](HERE / "books.json.gz")
    assert set(data) == set(original) == {f"{s}/{w}" for s in (-1, 1) for w in (5, 6, 7)}
    first = None
    for key, row in data.items():
        result = table(row, original[key], int(key[-1]), menu)
        if first is None:
            first = result
        assert first == result
    return first


def check():
    phases()
    upper_bound()
    initial = compare("clocks", C["BATCH"])
    held = compare("combined", C["HELD"])
    assert all(held[key] == initial[key] for key in held.keys() & initial.keys())
    return {**initial, **held}


if __name__ == "__main__":
    assert __debug__
    observed = check()
    for u, n in ((P, 3), (Y, 8), (P, 414), (P, 216), (Y, 576)):
        print(u, n, observed[u, n])
