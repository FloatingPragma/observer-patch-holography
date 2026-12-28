"""Sharp window witnesses for both ways of dating the same sixteen payments."""

import argparse
from fractions import Fraction as Q
import json

from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from report_pair import CUT, MODES, after_source, book, incidence, load  # noqa: E402


def witness(rows, a, b, offset, w, single):
    """Earliest feasible dates in supplied windows. Units are arbitrary."""
    last_x = last_y = None
    out = []
    for ticket, x, y in rows:
        start_x, start_y = a * x[2], offset + b * y[2]
        X = max(start_x, last_x) if last_x is not None else start_x
        Y = max(start_y, last_y) if last_y is not None else start_y
        if single:
            X = Y = max(X, Y)
        elif ticket[0] == 45:
            Y = max(Y, X)
        else:
            X = max(X, Y)
        assert 0 <= X - start_x <= a * w and 0 <= Y - start_y <= b * w
        assert X <= Y if ticket[0] == 45 else Y <= X
        assert not single or X == Y
        out.append([X - start_x, Y - start_y])
        last_x, last_y = X, Y
    return dict(gains=[a, b], offset66=offset, width=str(w), shifts=out)


def clocks(rows):
    # Each local sequence runs through the very same sixteen payments.
    assert len(rows) == 16 and all(
        x[1][1] < y[1][1] and x[2][1] < y[2][1] for x, y in zip(rows, rows[1:])
    )
    pairs = {t[2]: (x[2], y[2]) for t, x, y in rows}
    assert len(pairs) == 16
    assert all(t[:2] in ((45, 0), (66, 2)) for t, _, _ in rows)
    assert [pairs[t] for t in (638, 641, 646, 651, 656)] == [
        (1911, 1946),
        (1920, 1951),
        (1935, 1966),
        (1918, 1950),
        (1934, 1965),
    ]
    # For each permitted crossing i and opposite crossing j eliminate
    # the offset. With p=a/(a+b) the result is w >= A*p + B*(1-p).
    result = dict(entries=rows)
    for single, expected, gains in (
        (False, (Q(14, 31), Q(15, 31)), (465, 496, -75120)),
        (True, (Q(15, 11), Q(5, 11)), (55, 66, -23256)),
    ):
        constraints = {
            (x[2] - X[2], Y[2] - y[2])
            for i, x, y in rows
            if single or i[0] == 45
            for j, X, Y in rows
            if single or j[0] == 66
        }
        # The two active constraints suffice for the lower certificate.
        # Check all the others at their intersection and exhibit the dates.
        left, right = ((9, -5), (-15, 15)) if single else ((2, -1), (-14, 14))
        assert {left, right} <= constraints
        (A, B), (C, D) = left, right
        assert A > B and C < D
        p = Q(D - B, A - B - C + D)
        w = max(i * p + j * (1 - p) for i, j in constraints)
        assert (w, p) == expected and w == A * p + B * (1 - p) == C * p + D * (1 - p)
        result["oneDate" if single else "separateDates"] = witness(
            rows, *gains, w, single
        )
    return result


def run():
    src = load(CUT / "nested_sources/books-202-1501.json.gz")
    sites = {int(h): s for h, s in src["sites"].items()}
    words = load(HERE / "books.json.gz")
    common = None
    for m in (10, 11):
        state = after_source(
            sites, book(src["modes"]["location"]["runs"][str(m)]["words"])
        )
        for mode in MODES:
            rec, _, _, sent, got, _, _ = incidence(state, book(words[f"{m}/{mode}"]))
            rows = []
            for t in sent.keys() & got.keys():
                x, y = rec[sent[t]][:3], rec[got[t]][:3]
                if {x[0], y[0]} == {45, 66}:
                    rows.append((t, min(x, y), max(x, y)))
            rows.sort(key=lambda row: row[1])
            result = clocks(rows)
            if common is None:
                common = result
            assert common == result
    return common


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--record", action="store_true")
    args = ap.parse_args()
    if not __debug__:
        ap.error("enable assertions")
    data = json.dumps(run(), sort_keys=True, indent=2) + "\n"
    path = HERE / "windows.json"
    if args.record:
        path.write_text(data)
    assert path.read_text() == data
