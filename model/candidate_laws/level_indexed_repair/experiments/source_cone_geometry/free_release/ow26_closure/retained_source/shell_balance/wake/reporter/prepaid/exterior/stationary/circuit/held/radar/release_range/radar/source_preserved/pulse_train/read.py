"""Fit two local clocks to direct tickets, allowing separate offsets on the two legs."""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
SOURCE = run_path(str(HERE.parent / "read.py"))
load = SOURCE["OLD"]["load"]


def read_round(words, roster, clocks, edge):
    issues, arrivals, endpoint_books = {}, {}, {}
    for home_text, hex_words in words.items():
        home = int(home_text)
        count = clocks[home]
        ordinal = Counter()
        local = []
        for w in bytes.fromhex(hex_words):
            tag, op = divmod(w, 8)
            assert op < 6
            if op < 3:
                other = roster[home_text]["doors"][op]
                if other is None:  # an issue to the collar drain has no receiver
                    continue
                pair = (home, other)
                book = issues
            else:
                other = roster[home_text]["incoming"][op - 3]
                assert other is not None
                count += 1
                pair = (other, home)
                book = arrivals
            ordinal[pair] += 1
            key = (*pair, ordinal[pair])
            assert key not in book
            book[key] = (tag, count)
            local.append(key)
        clocks[home] = count
        if home in edge:
            endpoint_books[home] = local
    assert issues.keys() == arrivals.keys()
    assert all(issues[k][0] == arrivals[k][0] for k in issues)
    stream = [
        (k[:2], issues[k][1], arrivals[k][1])
        for k in issues
        if k[:2] in (edge, edge[::-1])
    ]
    target_book = endpoint_books.get(edge[1], [])
    outbound = next((k for k in target_book if k[:2] == edge), None)
    reply = None
    if outbound:
        after = target_book[target_book.index(outbound) + 1 :]
        reply = next((k for k in after if k[:2] == edge[::-1]), None)
    elapsed = arrivals[reply][1] - issues[outbound][1] if reply else None
    return stream, elapsed


def rate_interval(segments, edge, end_counts):
    """All constraints have form coefficient * q < rhs for target/caller period q."""
    lo, hi = Fraction(0), None
    possible = True
    lines = {0: 0}
    contacts = [[], []]
    for segment in segments:
        for direction, send_count, hear_count in segment:
            k = int(direction != edge)
            if 0 < send_count < end_counts[k]:
                contacts[k].append((send_count, hear_count))

    def restrict(coef, rhs):
        nonlocal lo, hi, possible
        lines[coef] = max(lines.get(coef, -rhs), -rhs)
        if coef == 0:
            possible &= rhs > 0
        elif coef > 0:
            if hi is None or rhs * hi.denominator < coef * hi.numerator:
                hi = Fraction(rhs, coef)
        elif rhs * lo.denominator < coef * lo.numerator:
            lo = Fraction(rhs, coef)

    for k, observations in enumerate(contacts):
        for (s, a), (u, b) in combinations(observations, 2):
            if k == 0:
                restrict(a - b, s - u + 1)
                restrict(b - a, u - s + 1)
            else:
                restrict(s - u - 1, a - b)
                restrict(u - s - 1, b - a)
    ok = possible and (hi is None or lo < hi)
    return (
        ("empty" if not ok else f"({lo}, {hi or 'infinity'})"),
        tuple(map(len, contacts)),
        spread_bound(lines),
    )


def spread_bound(lines):
    """Minimize the necessary one-way delay variation over period ratio q≥0."""
    hull = []
    for m, b in sorted(lines.items()):
        while hull:
            prev_m, prev_b, left = hull[-1]
            cross = Fraction(prev_b - b, m - prev_m)
            if left is None or cross > left:
                break
            hull.pop()
        hull.append((m, b, cross if hull else None))
    candidates = {Fraction(0), Fraction(1)}
    candidates.update(left for _, _, left in hull if left is not None and left > 0)

    def value(q):
        return max(m * q + b for m, b in lines.items())

    e, q = min((value(q), q) for q in candidates)
    active = [m for m, b in lines.items() if m * q + b == e]
    # An active nonpositive and nonnegative slope certify a global minimum;
    # at the left endpoint a single nonnegative slope suffices.
    assert max(active) >= 0 and (not q or min(active) <= 0)
    return str(e)


def inspect(arm, programme, trial, chart, source):
    run = trial["continuation"]
    edge = tuple(run["edge"])
    assert run["opening_clocks"] == [[0, 0], [0, 0]]
    clocks = defaultdict(int)
    draws = run["rounds"][programme]
    assert len(draws) == 48 or (programme == "on_reply" and not draws[-1]["returned"])
    initial = SOURCE["price"](trial["opening_bids"], source, chart)
    assert initial == (2, 2 if arm == "blank" else 1)
    streams, totals, spans, safe = [], [], [], []
    untouched = True
    for row in draws:
        stream, elapsed = read_round(row["words"], chart, clocks, edge)
        assert (elapsed is not None) == row["returned"]
        if programme == "on_clearance" or not row["returned"]:
            assert row["cleared"]
        prices = SOURCE["price"](row["bids"], source, chart)
        untouched &= all(not row["words"].get(str(h)) for h in source)
        if untouched:
            assert prices == initial
        streams.append(stream)
        totals.append(tuple(clocks[h] for h in edge))
        spans.append(elapsed)
        safe.append(untouched)
    quiet = sum(safe)
    half = len(draws) // 2
    bands = {}
    for label, start, stop in (
        ("quiet", 0, quiet),
        ("first", 0, half),
        ("second", half, len(draws)),
        ("all", 0, len(draws)),
    ):
        ends = totals[stop - 1] if stop else (0, 0)
        bands[label] = rate_interval(streams[start:stop], edge, ends)
    return spans, quiet, bands, totals


def main():
    data = load(HERE / "books.json.gz")
    assert set(data) == {"14", "18"}
    for width, panel in data.items():
        for mode in ("on_reply", "on_clearance"):
            rows = {
                arm: inspect(arm, mode, t, panel["roster"], panel["sources"])
                for arm, t in panel["trials"].items()
            }
            assert set(rows) == {"C3", "direct", "blank"}
            formed, vacant = rows["C3"][0], rows["blank"][0]
            paired = [
                x - y for x, y in zip(formed, vacant) if x is not None and y is not None
            ]
            reply_triggered = mode == "on_reply"
            expected_counts = (
                {-3: 1, -2: 6, -1: 14, 0: 10, 1: 5, 2: 11, 3: 1}
                if reply_triggered
                else {-2: 3, -1: 11, 0: 13, 1: 17, 2: 4}
            )
            assert Counter(paired) == expected_counts
            print(
                width,
                mode,
                "paired C3-minus-blank durations:",
                sorted(Counter(paired).items()),
            )
            for name, (spans, n, bands, totals) in rows.items():
                assert len(spans) == 48 and None not in spans
                assert bands["all"][0] == "empty"
                if reply_triggered:
                    assert n == 2
                    assert spans[:2] == ([2, 2] if name == "C3" else [1, 3])
                    expected_band = "(1/2, 3/2)" if name == "C3" else "empty"
                    assert bands["quiet"] == (expected_band, (3, 1), "0")
                else:
                    assert n == (0 if name == "C3" else 1)
                print(
                    name,
                    "first 5",
                    spans[:5],
                    "undisturbed prefix",
                    n,
                    "final clocks",
                    totals[-1],
                    "fits",
                    bands,
                )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
