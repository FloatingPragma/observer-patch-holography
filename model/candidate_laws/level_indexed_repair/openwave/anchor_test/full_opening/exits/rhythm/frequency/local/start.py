"""Withhold every date, including the launch, from the six-receipt reader."""

from bisect import bisect_right
from collections import Counter
from gzip import decompress
from hashlib import sha256
from itertools import pairwise, product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
L = run_path(str(HERE / "read.py"))
# START.md. Columns refer to the LAST measured difference.
WORDS = {
    (0, 0): ((5, 0, 6, 0, 4, 0), (None,) * 6),
    (1, 0): ((4, 2, 4, 0, 5, 0), (2, 5, 5, 5, 2, 2)),
    (0, 1): ((5, 3, 3, 0, 4, 0), (8, 12, 12, 12, 8, 8)),
    (1, 1): ((4, 3, 3, 0, 5, 0), (2, 6, 6, 6, 2, 2)),
}


def table(n):
    rows = {}
    for (a, b), (word, wait) in WORDS.items():
        for j in range(6):
            key = tuple(word[(j + i + 1 - n) % 6] for i in range(n))
            rows.setdefault(key, []).append((a, b, j, wait[j]))
    return rows


FIVE = table(5)


def read(marks):
    """No dates, absolute credit offset, preparation or neighbour labels."""
    assert len(marks) == 6
    steps = tuple(y - x for x, y in pairwise(marks))
    (result,) = FIVE[steps]
    return result


# Retrospective calibration with four ordinary-priority examples. Columns
# correspond to positions 3, 5 and 1 of WORDS, respectively.
SIGNS = {
    (0, 0): ("-+-++--+-+-+-", "-+-+-+-++--+-", "-++--+-+-++--"),
    (0, 1): ("-+-+++---+-+-", "---+-+-++--+-", "++--+-+-+++--"),
    (1, 0): ("+--++--+-+-+-", "+-+-+-++--++-", "-++--++--++--"),
    (1, 1): ("+--+++---+-+-", "--+-+-++--++-", "++--++--+++--"),
}
SEND = {
    word: (a, b, j, WORDS[a, b][1][j])
    for (a, b), group in SIGNS.items()
    for word, j in zip(group, (3, 5, 1), strict=True)
}


def trial(data, slots):
    _, intakes, reports, pages, _, _ = data
    book = L["Books"](slots, pages)
    ticks = book.ticks[18]
    receipts = {}
    i = 0
    for pos, heard, marks in intakes:
        i += len(heard)
        if 126 <= i <= 154:
            assert len(heard) == 1
            receipts[i] = pos, marks[1]
    # The local page at 32 alone cannot distinguish these preparations.
    page = book.rows[32][252:309]
    signed = page
    first_report = tuple(
        (pos, heard[0][0], marks[0])
        for pos, heard, marks in intakes
        if 253 <= pos <= 309
    )
    pulses = set()
    for (_, x), (_, y), (t, z) in zip(reports, reports[1:], reports[2:]):
        if z - y == 5 or (y - x, z - y) == (4, 3):
            assert t not in pulses
            pulses.add(t)
    outcomes = Counter()
    matches = dict(zip(book.got[32][25], book.sent[25][32], strict=True))
    covered = 0
    for i in range(131, 155):
        a, b, j, wait = read([receipts[t][1] for t in range(i - 5, i + 1)])
        pos = receipts[i][0]
        if pos in matches:
            sent = matches[pos]
            page = book.rows[25][sent - 13 : sent]
            key = "".join("+" if x >= 251 else "-" for x in page)
            assert SEND[key] == (a, b, j, wait), (key, a, b, j, wait)
            # Receipt and issue totals over the longer cycle alone do not help.
            full = book.rows[25][sent - 18 : sent]
            assert len(full) == 18 and sum(x >= 251 for x in full) == 9
            covered += 1
        after = book.front(32, receipts[i][0] + 1, True)[18]
        assert after <= len(book.rows[18])
        now = bisect_right(ticks, after)
        assert now + 24 <= reports[-1][0]
        ahead = sorted(t - now for t in pulses if 0 < t - now <= 24)
        assert (ahead[0] if ahead else None) == wait
        assert all(sum(k < t <= k + 12 for t in ahead) == a + b for k in range(13))
        outcomes[a, b, j] += 1
    assert covered == 12
    return outcomes, signed, first_report


def check():
    assert [len(table(n)) for n in range(1, 6)] == [6, 12, 17, 21, 24]
    assert any(len({row[3] for row in v}) > 1 for v in table(4).values())
    raw = decompress((HERE / "start.json.gz").read_bytes())
    assert (
        sha256(raw).hexdigest()
        == "78d9274acc607335983425715109b1c91977c77f2c5576b6d8340156d8b60156"
    )
    assert len(SEND) == 12 and len({s[-12:] for s in SEND}) == 11
    result = Counter()
    for (flag, cold, known, panel), base in zip(
        json.loads(raw), L["archive"](), strict=True
    ):
        assert [flag, cold, known] == base[:3]
        slots, h, lane = L["X"]["initial"](1744, flag, cold)
        start = [len(bytes.fromhex(cold[str(v)])) for v in L["V"]]
        quiet = {}
        dates = (0, 12, 35, 68, 85)
        for (job, data), expected in zip(
            panel, product(dates, dates, (0,), (300, 462)), strict=True
        ):
            assert job == list(expected)
            outcome, signed, first_report = trial(data, slots)
            assert quiet.setdefault("page", signed) == signed
            a, b = map(bool, job[:2])
            assert quiet.setdefault(a, first_report) == first_report
            assert outcome == {(a, b, j): 4 for j in range(6)}
            L["replay"](job, data, slots, h, lane, start, known, blind=True)
            result[a, b] += outcome.total()
    assert result.total() == 2400
    print("Blind phase, next pulse, counts and price:", result)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
