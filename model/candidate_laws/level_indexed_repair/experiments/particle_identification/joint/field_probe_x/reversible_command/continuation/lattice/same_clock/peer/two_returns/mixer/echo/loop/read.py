"""Sharp slack required at Y on the recorded strict order, with variable delivery."""

from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
ECHO = run_path(str(HERE.parent / "read.py"))
BASE = run_path(str(HERE.parents[2] / "enclosure/dates.py"))["BASE"]


def extension(todo, incoming, sends, ys, line, error, floor, strict, *, period=84):
    """Solve lower bounds in order, then verify every payment and local edge."""
    # Dates and bounds are integral in the supplied units. Across the
    # graph the strict steps together consume less than one such unit.
    n = len(todo) + 1
    pins = {event: (period * j, period * j) for stream in sends for j, event in stream.items()}
    for m, event in ys.items():
        pins[event] = line(m) - error, line(m) + error
    assert len(pins) == sum(map(len, sends)) + len(ys)
    times = {}
    before = min(lo for lo, _ in pins.values()) * n - n * (floor * n + 1)
    for node in todo:
        u, i = node
        low, high = pins.get(node, (None, None))
        t = low * n if low is not None else before
        if i > 1:
            t = max(t, times[u, i - 1] + strict)
        if node in incoming:
            t = max(t, times[incoming[node]] + floor * n + strict)
        if high is not None and t > high * n:
            return False
        times[node] = t
    for (u, i), t in times.items():
        if i > 1:
            assert t - times[u, i - 1] >= strict
        if (u, i) in incoming:
            assert t - times[incoming[u, i]] >= floor * n + strict
    assert all(lo * n <= times[e] <= hi * n for e, (lo, hi) in pins.items())
    return True


def audit(lab, key, double):
    p, _, d, _, _, f, y = lab["sites"]
    chart = {int(k): v for k, v in lab["chart"].items()}
    count = ECHO["R"]["replay"](lab, chart, key, {}, echo=66, double=double)
    books = {int(k): bytes.fromhex(w) for k, w in lab["runs"][key]["words"].items()}
    sent, receipts = BASE["match"](chart, books)
    assert len(sent) == count
    _, incoming, todo = BASE["project"](books, sent, ())
    ys = {m: (y, receipts[y][m - 1]) for m in range(22, 71)}
    sends = []
    for u in (p, d):
        issues = [
            (u, j) for j, c in enumerate(books[u], 1) if c == chart[u][0].index(f)
        ]
        stream = {j: issues[j - 1] for j in range(28, 95)}
        sends.append(stream)
        if not double:
            continue

        def via_f(start, stop):
            """Two actual payments with a strictly positive local gap at F."""
            a = sent[start]
            b = incoming[stop]
            assert a[0] == b[0] == f and a[1] < b[1]

        # Each outer bracket runs from a Y receipt to U's next indicated issue.
        for m, j in ((22, 30), (64, 82)):
            a = (y, ys[m][1] + 1)
            b = next(
                (u, i)
                for i in range(stream[j][1] - 1, 0, -1)
                if incoming.get((u, i), (None,))[0] == f
            )
            via_f(a, b)
        via_f(stream[68], ys[52])
        if key.endswith("late"):
            via_f(stream[67], ys[51])
        # Even on one sender the common floor has to be below half a period.
        reply = next(
            (u, i)
            for i in range(stream[30][1] + 1, stream[31][1])
            if incoming.get((u, i), (None,))[0] == f
        )
        via_f(stream[30], reply)

    def accepts(line, error, floor=0, strict=True):
        assert sum(map(len, sends)) + len(ys) == 183
        return extension(todo, incoming, sends, ys, line, error, floor, int(strict))

    if not double:
        # Same selected ordinals. With only the initial move no jitter is needed.
        assert accepts(lambda m: 112 * m - 14, 0)
        return count, None

    m, j = (52, 68) if key.endswith("early") else (51, 67)
    threshold = (Q(j) - 30 - Q(m - 22, 42) * 52) / 2
    b = int(84 * threshold)
    assert b == 84 * threshold

    # This line is an existence witness. The three brackets bound every line.
    def line(m):
        return 84 * 30 + b + 104 * (m - 22)

    for floor in (0, 42):
        assert accepts(line, b + 2 * floor, floor, False)
    assert accepts(line, b + 1)
    assert not accepts(line, b)
    assert accepts(line, 42) == key.endswith("early")
    return count, threshold


def check():
    total = 0
    for double in (False, True):
        for lab, pair in zip(
            ECHO["archive"]("double" if double else "books"), ("VS", "FS"), strict=True
        ):
            for timing, expected in (("early", Q(3, 7)), ("late", Q(23, 42))):
                count, floor = audit(lab, pair + timing, double)
                assert floor == (expected if double else None)
                total += count
    return total, Q(3, 7), Q(23, 42), Q(1, 28)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check())
