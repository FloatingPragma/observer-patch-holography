"""P's local repeat, the echo obstruction at U, and a surviving timing example."""

from collections import Counter
from itertools import groupby
from pathlib import Path
from runpy import run_path

PERIOD = run_path(str(Path(__file__).with_name("period.py")))
C = PERIOD["C"]
extend = run_path(str(Path(__file__).with_name("history.py")))["extend"]


def letters(chart, books, row, names):
    out, inc = chart[row][:2]
    return "".join(
        names[out[d]] if d < 3 else names[inc[d - 3]].lower() for d in books[row]
    )


def positions(word, letter):
    return [i for i, x in enumerate(word) if x == letter]


def between(book, i, j):
    return book[i + 1 : j + 1]


def groups(book, mark, end, target, origin):
    """Use the marked contact as phase origin for its group."""
    pins = {}
    t = 0
    for incoming, js in groupby(range(len(book)), lambda j: book[j].islower()):
        slots = list(js)
        t += 3 if incoming else 1
        if slots[-1] < mark or slots[0] > end:
            continue
        hit = [j for j in slots if book[j].upper() == target]
        assert len(hit) <= 1 and len(slots) <= 3
        center = hit[0] if hit else slots[0]
        for j in slots:
            pins[j] = 16 * t + j - center
    return {j: n - pins[mark] + 16 * origin for j, n in pins.items()}


def verify(lev, rev, pr, case, paid, pre, end):
    ch, roles = C["panel"](lev, pr)
    u, c, p, s = roles[0], roles[1], roles[7], roles[8]
    address = C["address"](lev, pr)[1]
    before = C["pages"](roles, pre)
    assert before[p] == before[u] == b""
    words = C["after"](roles, before, end)
    C["check_books"](ch, words)
    P = letters(ch, words, p, {u: "U", address[2020]: "A", address[2046]: "B"})
    U = letters(ch, words, u, {p: "P", c: "C", s: "S"})
    send, echo = positions(P, "U"), positions(P, "u")
    read, reply = positions(U, "p"), positions(U, "P")
    # Index 4 is P5. The first nonmatching interval starts at P_stop.
    phase = ("ua", "au")[pr]
    stop = next(
        j + 1
        for j in range(4, len(send) - 1)
        if between(P, send[j], send[j + 1]) != "bA" + phase + "BU"
    )
    family = case in (54, 71, 84)
    want = (31 + rev if paid else 16 + family) if lev == 202 else (15 if paid else 11)
    assert stop == want and P[: send[stop - 1] + 1] == phase + "BU" + (
        "bA" + phase + "BU"
    ) * (stop - 1)
    pd = groups(P, send[4], send[stop - 1], "U", 0)
    ud = groups(U, read[4], read[stop - 1], "P", 1)
    for j in range(4, stop):
        t = 16 * 8 * (j - 4)
        assert pd[send[j]] == t and ud[read[j]] == t + 16
        if j < stop - 1:
            assert reply[j] < read[j] < reply[j + 1] < read[j + 1]
            assert send[j] < echo[j + 1] == send[j] + 3 + pr < send[j + 1]
            assert ud[reply[j + 1]] == t + 16 * 6 and pd[echo[j + 1]] == t + 16 * 7
    if lev == 202 and paid and case != 3:
        # A starts long and B starts short. Compare two turns from a long one.
        j = 4 + family
        turns = [between(U, read[i], read[i + 1]) for i in (j, j + 1)]
        waits = [between(U, read[i], reply[i + 1]) for i in (j, j + 1)]
        assert turns == (["CScsPCp", "SsPcp"], ["cCSscPCp", "SsPp"])[pr]
        assert waits == (["CScsP", "SsP"], ["cCSscP", "SsP"])[pr]
        assert Counter(turns[0]) == Counter(turns[1] + "CC" + "cc" * pr)
        assert Counter(waits[0]) == Counter(waits[1] + "C" + "c" * (1 + pr))
    # Every group date (before slot offsets) is distinct across the two books.
    # A shift by 4 slots of an entire arrival group cannot change this order.
    assert all(abs(y - x) >= 12 for x in pd.values() for y in ud.values())
    readings = []
    for incoming, block in groupby(U, str.islower):
        if incoming:
            group = "".join(block)
            if "p" in group:
                readings.append(str(int("c" in group)))
    bits = "".join(readings[4:stop])
    if paid and lev == 202 and case == 54:
        assert bits[:17] == "01010101111111111"
        assert PERIOD["period"](bits[:17]) == 17
        assert bits[17] == "1" and PERIOD["period"](bits[:18]) == 18
    if paid and case == 3:
        assert bits == "1" * (stop - 6) + "00"
        assert PERIOD["period"](bits) == stop - 4
    return stop, extend(ch, words, {p: pd, u: ud})


def check():
    counts, pages = Counter(), 0
    for lev, rev, pr, case, arms in C["archive"](False):
        for paid, (pre, _, _, end, _, _) in enumerate(arms):
            stop, size = verify(lev, rev, pr, case, paid, pre, end)
            counts[lev, rev, paid, stop] += 1
            pages += size
    print("level / reverse / occupied / last P / arms")
    for key, n in sorted(counts.items()):
        print(*key, n)
    assert sum(counts.values()) == 72 and pages == 910764
    print("All 72 arms. Release entries in the order check:", pages)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
