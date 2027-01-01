"""One registered leaf, its own door codes and direct N credit marks."""
from itertools import product
from pathlib import Path
from runpy import run_path


def _stream(x, word, marks):
    """Emit (last local operation, last causal issue) for each C_j, j >= 1."""
    door = {"W": 0, "P": 2, "Z": 2}[x]
    receipts = [i for i, op in enumerate(word, 1) if op >= 3]
    m = list(map(int, marks))
    assert len(m) == len(receipts) and all(a <= b for a, b in zip(m, m[1:]))
    j = 0
    credit = 16
    while m and m[-1] >= credit - 2:
        while j < len(m) and m[j] < credit:
            j += 1
        assert j and 1 <= credit - m[j-1] <= 3
        r = receipts[j-1]
        stop = receipts[j] if j < len(m) else len(word) + 1
        position = r + 1
        assert position < stop
        if x == "W":
            eligible = [i for i in range(r+1, stop) if word[i-1] == door]
            prefix = eligible[:credit - m[j-1]]
            if prefix:
                position = prefix[-1]
        yield position, 1 + word.rindex(door, 0, position)
        credit += 14


def cuts(x, word, marks):
    """All windows for a complete tour. Include the W opening if x is W."""
    return list(_stream(x, word, marks))


def arrivals(x, word, marks):
    """Which N credit received each last causal issue?"""
    m = list(marks)
    door = {"W": 0, "P": 2, "Z": 2}[x]
    receipt = {"W": 5, "P": 3, "Z": 3}[x]
    result = []
    i = j = 0
    for _, issue in cuts(x, word, m):
        i += word.count(receipt, j, issue)
        j = issue
        r = 1 + word.rindex(receipt, 0, issue)
        k = word.count(door, r, issue)
        assert 1 <= k <= 3 and (x == "W" or issue == r+1)
        result.append(int(m[i-1]) + k)
    return result


def cut(x, word, marks, credit):
    """One cut after a mark >= credit or at the declared end of a complete tour."""
    m = list(marks)
    assert credit >= 16 and (credit-2) % 14 == 0 and m[-1] >= credit-2
    return next(pair for j, pair in enumerate(_stream(x, word, m), 1)
                if 2 + 14*j == credit)


def check():
    local = run_path(str(Path(__file__).resolve().with_name("read.py")))
    d, starts = local["D"], local["CUTS"]

    def run(start, pair):
        a, b = pair
        mid, events = d["move"](start, "".join(k + "NNNNNN" for k in (a, b, b)))
        end, books, position, _ = d["transition"](start, pair)
        (tail,) = (w for adj in ("NNNNNNN", "NNNNWWW", "NWWWWWW")
                   for s, w in [d["move"](mid, adj)] if s in starts)
        assert d["books"](events + tail) == books
        marks = {i: [] for i in (1, 2, 3)}
        credit = 2
        for i, op in events + tail:
            if op >= 3:
                if i:
                    marks[i].append(credit)
                else:
                    credit += 1
        assert credit == 16
        return end, books, position, marks

    pairs = [a+b for a, b in product("NWPZ", repeat=2)]
    arcs = {(s, p): run(s, p) for s in starts for p in pairs}
    assert len(arcs) == 144
    for end, words, pos, marks in arcs.values():
        for i, x in enumerate("WPZ", 1):
            w, m = words[i], marks[i]
            assert 14 <= m[-1] <= 16 and 2 <= m[0] <= 4
            expected = pos[i], 1 + w.rindex(d["FIRST_DOOR"][i], 0, pos[i])
            assert cuts(x, w, m) == [expected]
            paid = 1 + words[0].rindex(d["AT_N"][i], 0, pos[0])
            assert arrivals(x, w, m) == [2 + sum(op >= 3 for op in words[0][:paid])]
            for pair in pairs:
                _, following, _, sent = arcs[end, pair]
                book = w + following[i]
                report = m + [k + 14 for k in sent[i]]
                # Stop at the first direct mark at or above C_1.
                n = next(j for j, k in enumerate(report, 1) if k >= 16)
                r = [j for j, k in enumerate(book, 1) if k >= 3][n-1]
                assert cut(x, book[:r], report[:n], 16) == expected

    # Equal complete marked words can hide how many issues N has made.
    def trace(i, commands):
        s, w, m = local["START"], b"", []
        positions = []
        n = 0
        for j, pair in enumerate(commands.split()):
            s, books, pos, marks = arcs[s, pair]
            w += books[i]
            m += [k + 14*j for k in marks[i]]
            positions.append(n + pos[0])
            n += len(books[0])
        assert s == local["START"]
        return (w, m), positions

    for i, a, b, j, expected in (
        (1, "PN NP", "ZN NZ", 1, (52, 51)),
        (2, "NZ WN ZW", "NZ ZN WW", 2, (105, 106)),
        (3, "NW WP NP NP", "NW PW NW NP", 2, (97, 98)),
    ):
        wa, pa = trace(i, a)
        wb, pb = trace(i, b)
        assert wa == wb and (pa[j-1], pb[j-1]) == expected


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
    print("W, P, Z individually. 144 finishes and 2304 adjacent commands each.")
