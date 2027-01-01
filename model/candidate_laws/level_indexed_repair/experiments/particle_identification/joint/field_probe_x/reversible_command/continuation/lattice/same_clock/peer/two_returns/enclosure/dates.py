"""Intervention control for dating a leaf from the locally delivered mark."""

from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
READ = run_path(str(HERE / "read.py"))
EXP = next(p for p in HERE.parents if p.name == "experiments")
EQUAL = run_path(
    str(
        EXP
        / "collective_current/phase_transport/paired_clock/period_bounds/dispatch/rate_error/equal_flights.py"
    )
)
BASE = EQUAL["BASE"]


def block(p, mid, n, books, sent):
    """Where is P's receipt relative to the leaf in the same issue block?"""
    start = stop = n
    w = books[mid]
    while start > 1 and w[start - 2] < 3:
        start -= 1
    while stop < len(w) and w[stop] < 3:
        stop += 1
    for i in range(start, stop + 1):
        u, j = sent.get((mid, i), (-1, 0))
        if u == p:
            assert i != n
            return i < n, books[p][j - 1]
    return None


def trial(lab, arm, site):
    p, h, d, s, x, f, y = lab["sites"]
    chart = {int(u): v for u, v in lab["chart"].items()}
    books = {int(u): bytes.fromhex(v) for u, v in lab["runs"][arm]["words"].items()}
    sent, receipts = BASE["match"](chart, books)
    latest, incoming, todo = BASE["project"](books, sent, (p, h, x, y))
    direct, turns, _, _ = BASE["turns"](books, latest, incoming, (p, h), 104)
    tags = {}
    for u, name in ((x, "X"), (y, "Y")):
        marks = READ["read_marks"](lab, arm, name)
        for ordinal, (reference, q, _, _) in marks.items():
            if not 1 <= q <= 104:
                continue
            mark = u, receipts[u][ordinal - 1]
            mid, n = incoming[mark]
            tags[mark] = reference, q, block(p, mid, n, books, sent)
    if site and arm in ("SA", "SB"):
        a, b, c = (42, 15, 92) if arm == "SA" else (114, 39, 256)
        assert sent[s, a] == (x, b) and sent[s, a + 1] == (p, c)
        assert turns[p, c] == tags[x, b][1] - 3 and books[p][c - 1] == 4
    if arm in ("FA", "pilot"):
        if not site:
            assert sent[f, 84] == (p, 97) and sent[f, 85] == (y, 29)
            assert turns[p, 97] == tags[y, 29][1] - 3 and books[p][96] == 5
        else:
            assert sent[f, 76] == (y, 25) and sent[f, 77] == (p, 86)
            assert turns[p, 86] == tags[y, 25][1] - 3 and books[p][85] == 3
    if arm == "pilot":
        if not site:
            assert sent[p, 256] == (s, 114) and sent[s, 115] == (x, 39)
            assert sent[s, 117] == (p, 257) and books[s][113:115] == bytes([4, 1])
            assert turns[p, 256] == turns[p, 257] == tags[x, 39][0] == 49
            assert tags[x, 39][2] == (False, 3) and books[p][255] == 2
            assert sent[y, 30] == (f, 86) and sent[p, 98] == (f, 87)
            assert sent[f, 90] == (p, 103)
            assert turns[p, 103] == turns[p, 98] == tags[y, 29][0] + 1
        else:
            assert sent[y, 26] == (f, 78) and sent[p, 88] == (f, 80)
            assert sent[f, 83] == (p, 91)
            assert turns[p, 91] == turns[p, 88] == tags[y, 25][0] + 1

    def fit(slots, delta, transfer):
        # Half-slot units throughout. Slots 17 and 19 follow the existing tests.
        T = 2 * slots
        phase = (0, 2, 6, slots + 7, slots + 9, slots + 13)
        flight = 8
        shift = phase[1 + site] + flight - phase[4]
        pins = {
            (u, i): j * T + phase[books[u][i - 1]] + int(u == h) * shift
            for (u, i), j in turns.items()
        }
        assert all(pins[b] - pins[a] == flight for a, b in direct)
        for mark, (k, q, other) in tags.items():
            target = phase[4]
            if not delta:
                k = q - 3
            elif other is not None:
                before, code = other
                if before and phase[code] >= target:
                    target = phase[code] + delta
                if not before and phase[code] <= target:
                    target = phase[code] - delta
            pins[mark] = k * T + target
        if transfer:
            # Keep 34 equal to P's 3→4 or the proposed half-slot control.
            # At B a fixed 45 of t-r realizes the shared price on 452.
            for n, op in enumerate(books[f], 1):
                if op != 4 or books[f][n - 1 : n + 1] != bytes([4, 5]):
                    continue
                sender = incoming[f, n + site]
                if sender not in turns:
                    continue
                pins[f, n] = pins[sender] + flight - site * (phase[5] - phase[3])
                if site:
                    pins[f, n + 1] = pins[f, n] + phase[5] - phase[3]
                if n > 1 and books[f][n - 2] == 3:
                    pins[f, n - 1] = pins[f, n] - transfer
        dates = EQUAL["exact"](todo, pins, sent, incoming, flight, True)
        if not dates:
            return False
        if transfer:
            unit = len(todo) + 1
            if arm == "pilot":
                slack = T - phase[5] - transfer
                if not site:
                    assert (
                        dates[s, 115] - dates[s, 114]
                        == (slack + transfer - 2 - delta) * unit
                    )
                    assert dates[y, 30] - dates[y, 29] == (slack - delta) * unit
                else:
                    assert dates[y, 26] - dates[y, 25] == (slack + delta) * unit
            for n in range(1, len(books[f])):
                sender = incoming.get((f, n + site))
                if sender not in turns:
                    continue
                if books[f][n - 1 : n + 2] == bytes((4, 5, 2)):
                    assert (
                        dates[f, n + 2] - dates[f, n] == (phase[5] - 2 * flight) * unit
                    )
                if n > 1 and books[f][n - 2 : n + 1] == bytes((3, 4, 5)):
                    assert dates[f, n] - dates[f, n - 1] == transfer * unit
        return True

    return (
        len(sent),
        len(tags),
        tuple(
            fit(*v)
            for v in (
                (19, 0, 0),
                (19, 2, 2),
                (19, 4, 2),
                (17, 2, 1),
                (17, 2, 2),
                (17, 1, 1),
            )
        ),
    )


def check():
    rows = {}
    for name in ("pilot", "joint", "books"):
        for i, lab in enumerate(READ["archive"](name)):
            for arm in lab["runs"]:
                if name == "pilot":
                    assert set(lab["runs"]) == {"pilot"}
                    chart = {int(u): v for u, v in lab["chart"].items()}
                    READ["replay"](
                        lab["sites"], chart, arm, lab["runs"][arm], lab["marks"], True
                    )
                if (i, arm) in rows:
                    continue
                rows[i, arm] = trial(lab, arm, i)
    return rows


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check())
