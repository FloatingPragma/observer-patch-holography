"""What can W read about independently purchased work without grant boundaries?"""

from collections import Counter
from functools import cache
from itertools import combinations
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
BOOK = run_path(str(HERE / "books.py"))


def read_bill(n, change, late):
    """Use only the final count, one C increment and W's threshold bit."""
    if n == 31:
        if late and change in (0, 1, 2):
            return 6 if change == 2 else 5
        if not late and change in (2, 4):
            return 5
    elif n == 32 and change in (0, 1, 2, 3, 4):
        return 3 if change < 2 else 4
    raise ValueError("outside the calibrated menu")


def measure(tape, reports):
    receipts = [j for j, d in enumerate(tape) if d >= 3]
    n = len(receipts)
    if n != len(reports) or n not in (31, 32):
        raise ValueError("incomplete or unknown book")
    change = reports[7] - reports[0] if n == 31 else reports[31] - reports[28]
    return read_bill(n, change, receipts[6] - 6 > 18)


def possible(panel, key):
    """Enumerate possible readings by suffix, retaining no origin in the final test."""
    w, c = panel.w, panel.c
    start = bytes(len(panel.names))
    for part in panel.opening(key):
        start, reports = BOOK["carry"](part, start, c, w)
        assert not reports
    counts = [0] + [sum(d >= 3 for d in panel.word(key, 0, j)) for j in range(1, 34)]
    table = {}
    for i, row in enumerate(panel.runs[key]["edges"]):
        for j, part in enumerate(row, i+1):
            events = BOOK["join"](part, panel.ports)
            tape = panel.word(key, i, j)
            receipts = [m for m, d in enumerate(tape) if d >= 3]
            assert len(receipts) == counts[j] - counts[i]
            assert len(tape) == 2*len(receipts) + j-1-max(0, i-1)
            issue_count = None
            if counts[i] < 7 <= counts[j]:
                past = counts[i] + max(0, i-1)
                before = 6 - counts[i]
                issue_count = past + receipts[before] - before
            table[i, j] = events, issue_count

    @cache
    def suffix(i, state):
        if i == 33:
            return 1, {(b"", None)}
        ways, readings = 0, set()
        for j in range(i+1, 34):
            events, issue_count = table[i, j]
            next_state, now = BOOK["carry"](events, state, c, w)
            count, later = suffix(j, next_state)
            ways += count
            for tail, count_at_seven in later:
                assert count_at_seven is None or issue_count is None
                reading = count_at_seven if issue_count is None else issue_count
                readings.add((now + tail, reading))
        assert ways == 1 << (32-i)
        return ways, readings

    ways, root = suffix(0, start)
    suffix.cache_clear()
    assert all(len(r) == counts[-1] and count is not None for r, count in root)
    return ways, root


def pairs(rows, n):
    """All two-sample differences that work given length and the issue bit."""
    group = [(r, bit, bill) for (r, bit), bill in rows.items() if len(r) == n]
    # The same bit by itself can occur with either bill.
    assert len({bill for _, bit, bill in group if bit}) == 2
    for i, j in combinations(range(n), 2):
        values = {}
        for r, bit, bill in group:
            if values.setdefault((bit, r[j]-r[i]), bill) != bill:
                break
        else:
            yield i+1, j+1


def check(panel):
    total = 0
    full, rows, issues = {}, {}, {}
    for key in panel.runs:
        ways, records = possible(panel, key)
        total += ways
        full[key] = {r for r, _ in records}
        for r, count in records:
            bit = count > 18
            n = len(r)
            change = r[7]-r[0] if n == 31 else r[31]-r[28]
            assert read_bill(n, change, bit) == panel.bills[key]
            relative = bytes(x-r[0] for x in r)
            issues.setdefault(relative, {}).setdefault(panel.bills[key], set()).add(count)
            assert rows.setdefault((relative, bit), panel.bills[key]) == panel.bills[key]
    shared = [record for record in issues.values() if len(record) > 1]
    assert len(issues) == 5035 and len(shared) == 20
    assert all(max(v[5]) == 18 and min(v[6]) == 19 for v in shared)
    assert total == 15 * 2**32
    assert sum(map(len, full.values())) == 6387
    assert Counter(rows.values()) == {3: 2549, 4: 2853, 5: 772, 6: 228}
    for relative in (False, True):
        versions = {k: {bytes(x-r[0] for x in r) if relative else r for r in readings}
                    for k, readings in full.items()}
        ties = {(x, y): len(versions[x] & versions[y]) for x, y in combinations(sorted(full), 2)
                if panel.bills[x] != panel.bills[y] and versions[x] & versions[y]}
        assert ties == {("0", "blank"): 18, ("1", "blank"): 5, ("blank", "donor 1 plus "): 5}
    assert list(pairs(rows, 31)) == [(1, 8), (2, 8), (3, 8)]
    assert list(pairs(rows, 32)) == [(29, 32), (30, 32)]
    return total, len(rows)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check(BOOK["Panel"]()))
