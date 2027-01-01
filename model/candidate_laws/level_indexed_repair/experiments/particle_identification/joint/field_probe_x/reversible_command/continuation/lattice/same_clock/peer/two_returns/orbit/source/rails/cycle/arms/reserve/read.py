"""Decode the release from P's own payments. Open H's book after prediction."""

from functools import cache
from gzip import decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
S = run_path(str(HERE.parent / "check_single.py"))
C = S["C"]
M = S["M"]
DIGEST = {
    "books": "206271a4e37f9dd005559eae2e48bdcfd10b63b0624b12767d7c2aeb41e10f12",
    "both": "7eb3753d615b0f27565fc43495720d855e3da0af97c065fdb9be0b29babd2f3d",
}
SHIFTS = {"C": 3, "D": -3, "none": 0}
LEADS = range(-3, 5)


@cache
def chart(level, side):
    return next(
        x
        for x in C["load"]("arms" + str(level))
        if x["side"] == side and not x["bias"] and not x["priority_reversed"]
    )


def panels(name):
    raw = decompress((HERE / (name + ".json.gz")).read_bytes())
    assert sha256(raw).hexdigest() == DIGEST[name]
    data = json.loads(raw)
    assert [(t["level"], t["side"]) for t in data] == list(product((2, 202), (1, 2)))
    for t in data:
        lab = chart(t["level"], t["side"])
        assert lab["ids"] == t["ids"]
        yield lab, t["rows"]


def check_opening(lab, row, q, m, n, tag):
    stock = lab["stock"][:]
    for i in (3, 7, 9):
        stock[i] += q
    stock[6] += m
    stock[8] += n
    stock[7] += int(tag == "C")
    stock[9] += int(tag == "D")
    assert row["stock"] == stock and "pulses" not in row and "actions" not in row
    C["replay"](lab, row, "", 0)


def segment(lab, row, start=1, stop=None):
    """All P entries from issue group start, ending before group stop."""
    book = bytes.fromhex(row["words"][0])
    door = lab["near"][0].index(lab["ids"][1])
    starts = [i for i, x in enumerate(book) if x == door]
    a = starts[start - 1]
    b = len(book) if stop is None else starts[stop - 1]
    first, last = (sum(x >= 3 for x in book[:i]) for i in (a, b))
    return book[a:b], tuple(row["front"][0][first:last])


def observe(lab, row):
    # P sees A, B after its own numbered triples and H's delivered credits.
    # No use of H's private entries here.
    return C["buyer"](lab, row, 0, 320)


def onset(a, start):
    return next(j for j in range(start + 3, len(a) + 1) if a[j - 1] != a[j - 4])


def early(marks, a, start):
    # Difference between the zero of A and the zero of the other pattern.
    (anchor,) = (j for j in range(start, start + 3) if a[j - 1] == 0)
    (missing,) = (
        j
        for j in range(start, start + 3)
        if marks[j + 1] - marks[j] - 1 - a[j - 1] == 0
    )
    return (missing - anchor) % 3


def identify(first, count, tag):
    # This reader knows the allowed eight leads and the destination of
    # the extra unit. Neither Q nor the door orientation is an input.
    (d,) = [
        d for d in LEADS if abs(d) % 3 == first and M[(d + SHIFTS[tag]) % 8] == count
    ]
    return max(0, d), max(0, -d)


def forecast(a, event, m, n, tag):
    # A's eight earlier returns give the oriented waveform in this run.
    cycle = a[event + 15 : event + 23]
    assert len(cycle) == 8
    return tuple(
        tuple(cycle[(i + offset) % 8] for i in range(64))
        for offset in (m + 3 * (tag == "C"), n + 3 * (tag == "D"))
    )


def predict(marks, a, tag, delay=0):
    # The last required direct receipt is event+55+delay.
    (r,) = {early(marks, a, j) for j in range(8, 27)}
    (event,) = {onset(a, j) for j in range(8, 27)}
    late = S["p_read"](marks, event + 16 + delay)
    if tag == "none":
        return event, late, None
    m, n = identify(r, late, tag)
    return event, late, forecast(a, event, m, n, tag)


def expenses(lab, row):
    # Three consecutive full turns at a donor cost nine issues minus
    # two returns. Count between two payments through the same door.
    for u in (3, 7, 9):
        tape = bytes.fromhex(row["words"][u])
        door = lab["near"][u].index(lab["ids"][u - 1])
        posts = [j for j, x in enumerate(tape) if x == door]
        for k in range(8, 27):
            segment = tape[posts[k] : posts[k + 3]]
            assert (
                sum(z < 3 for z in segment) == 9 and sum(z >= 3 for z in segment) == 2
            )


def verify(lab, row):
    q, d, tag = row["q"], row["d"], row["selector"]
    check_opening(lab, row, q, max(0, d), max(0, -d), tag)
    expenses(lab, row)
    marks, (a, b) = observe(lab, row)
    event, late, words = predict(marks, a, tag)
    assert late == M[(d + SHIFTS[tag]) % 8]
    assert event == {84: 38, 223: 98, 342: 149}[q]
    for delay in range(8):
        assert predict(marks[: event + 56 + delay], a[: event + 23], tag, delay) == (
            event,
            late,
            words,
        )
    _, (c, e) = C["buyer"](lab, row, 1, 320)
    assert {S["h_read"]((c, e), j) for j in range(event + 16, event + 24)} == {late}
    if words:
        assert words == tuple(x[event + 63 : event + 127] for x in (c, e))
    return event, (a, b, c, e)


def compare(lab, rows):
    index = {(r["q"], r["d"], r["selector"]): r for r in rows}
    assert len(rows) == len(index) == 72
    data = {key: verify(lab, r) for key, r in index.items()}
    for q in (84, 223, 342):
        # Control for the destination at fixed cost.
        count = 0
        for d in LEADS:
            x, y = (index[q, d, t] for t in ("C", "D"))
            assert segment(lab, x, 1, 31) == segment(lab, y, 1, 31)
            count += int(M[(d + 3) % 8] != M[(d - 3) % 8])
        assert count == 6
        # The matched sign swaps coincide across the stated reader window.
        # The very last entries can break this symmetry on the small reserve.
        for t in SHIFTS:
            for d in (1, 2, 3):
                x, y = (index[q, k, t] for k in (d, -d))
                assert segment(lab, x, 1, 31) == segment(lab, y, 1, 31)
                assert (segment(lab, x, 1, 321) == segment(lab, y, 1, 321)) == (
                    t == "none"
                )
        positions = [(a, index[q, a, "C"], index[q, -a, "D"]) for a in range(-3, 4)]
        assert all(
            segment(lab, x, 1, 321) == segment(lab, y, 1, 321) for _, x, y in positions
        )
        tail = {d for d, x, y in positions if segment(lab, x) != segment(lab, y)}
        expected = (
            set()
            if q != 84
            else ({-2, -1, 1} if lab["side"] == 1 else {-2, -1, 1, 2, 3})
        )
        assert tail == expected
    # Compare a larger reserve with the same initial door phases.
    for d, t in product(LEADS, SHIFTS):
        e0, u = data[223, d, t]
        e1, v = data[342, d, t]
        assert e1 - e0 == 51
        for i in (0, 2, 3):
            assert u[i][15:239] == v[i][66:290]
        assert u[1][15:239] == v[1][15:239] != v[1][66:290]
    print(
        lab["level"],
        lab["side"],
        "48 signed predictions, 24 controls. Shift 51 on A, C, D.",
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    S["models"]()
    for lab, rows in panels("books"):
        compare(lab, rows)
