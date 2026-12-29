"""Read the marked clock windows and construct exact flat controls for all actual tickets."""

from fractions import Fraction as F
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PREVIOUS = HERE.parents[1] / "delay_bracket"
prior = run_path(str(PREVIOUS / "roundtrips.py"))
Books = prior["Books"]


def full_trace(row, closing, roster):
    book = Books(roster)
    history = []
    marks = []

    def phase(words):
        last = None
        for word in words:
            ticket = book.take(word)
            payer, payee, debit_date, credit_date = book.events[ticket]
            last = (ticket, payer, payee, debit_date, credit_date)
            history.append(last)
        return last

    marks.append(phase(row["opening"]))
    phase(step["entries"] for step in row["cuts"])
    marks.append(phase(raw for _, raw in row["ack1"]))
    marks.append(phase(row["closing"]))
    marks.append(phase(raw for _, raw in row["ack2"]))
    marks.append(phase(closing))
    assert len(closing) == 3
    for a, b in zip(marks, marks[1:]):
        assert (a[0], "in") in book.past[b[0], "out"]
    return history, marks


def clocks(q, ratio, epsilon):
    """Stationary witnesses, with independently specified actual receipt dates."""
    # One local physical duration may have any scale. Fix two of the
    # pilot's intervals to one only as a choice of units.
    pilot = [F(0), ratio, ratio + 1, ratio + 2]
    if q == 1:
        # On dark both P and B have constant receipt periods.
        assert ratio == 1
        gap = 2 - 3 * epsilon / 4
        middle = [epsilon + i * gap for i in range(3)]
    else:
        # Credit q precedes the first reply; the next two middle receipts
        # follow pilot credits 3 and 4 respectively.
        middle = [epsilon + i * (ratio - 2 * epsilon) / (q - 1) for i in range(q)]
        middle.extend([ratio + 1 + epsilon, ratio + 2 + 3 * epsilon])
    return pilot, middle


def stationary_witness(history, pilot, middle, pdates, mdates, pos):
    """Every original ordered ticket propagates directly at c=1 in a stationary chart."""
    # The nearest two fixed dates and the full list of sites give a strictly
    # positive common radius unit. All stations stay at distinct positions.
    receive_dates = {}
    for i, (_, _, h, _, n) in enumerate(history):
        if h in (pilot, middle):
            dates = pdates if h == pilot else mdates
            receive_dates[i] = dates[n - 1]
    pins = sorted(receive_dates.items())
    assert pins[0][0] == 0 and pins[-1][0] == len(history) - 1
    gaps = []
    for (i, t), (j, u) in zip(pins, pins[1:]):
        gap = (u - t) / (j - i)
        assert gap > 0
        gaps.append(gap)
        for step in range(1, j - i):
            receive_dates[i + step] = t + step * gap
    assert max(pos.values()) - min(pos.values()) < min(gaps)
    last = receive_dates[0] - 1
    prev_credit = {}
    for i, (ticket, u, v, cu, cv) in enumerate(history):
        arrive = receive_dates[i]
        issue = arrive - abs(pos[u] - pos[v])
        assert last < issue < arrive
        assert cu == prev_credit.get(u, 0) and cv == prev_credit.get(v, 0) + 1
        prev_credit[v] = cv
        last = arrive


def variability(dates):
    gaps = [b - a for a, b in zip(dates, dates[1:])]
    return max(gaps) / min(gaps)


def main():
    # Reads both the original charged-work price panels and crossed mounting controls.
    prior["compare"]()
    old = prior["load"](PREVIOUS / "roundtrips.json.gz")
    close = json.loads(gzip.decompress((HERE / "closing.json.gz").read_bytes()))
    for key, final in close.items():
        sign, route, source, on = key.split("/")
        assert on == "1"
        history, marks = full_trace(old["rows"][key], final, old["roster"])
        pilot, middle = marks[0][1:3]
        assert (pilot, middle) == (
            (33358343, 33358336) if sign == "0" else (32674310, 32674305)
        )
        q = 1 if source == "0" else (3 if route == "return" else 2)
        assert [(u, v, cu, cv) for _, u, v, cu, cv in marks] == [
            (pilot, middle, 1, 1),
            (middle, pilot, q, 2),
            (pilot, middle, 3, q + 1),
            (middle, pilot, q + 1, 4),
            (pilot, middle, 4, q + 2),
        ]
        assert [m[0][2] for m in marks] == [1, 1, 2, 2, 3]
        for eps in (F(1, 10), F(1, 1000)):
            for ratio in (F(1), F(7, 5)) if q == 3 else (F(1),):
                p, m = clocks(q, ratio, eps)
                # For fixed epsilon all science and dark arms share one geometry,
                # one initial marker date at the middle and one pilot period
                # on the ratio=1 branch, including both signs and diversions.
                homes = sorted(map(int, old["roster"]))
                pos = {h: i * eps / (1000 * len(homes)) for i, h in enumerate(homes)}
                stationary_witness(history, pilot, middle, p, m, pos)
                product = variability(p) * variability(m)
                if q == 1:
                    assert product == 1
                else:
                    assert (
                        product
                        == ratio * (q - 1) * (1 + 2 * eps) / (ratio - 2 * eps)
                        > q - 1
                    )
        print(
            key,
            "middle first reply at",
            q,
            "raw two-way product",
            q,
            "stationary witnesses passed",
        )
    assert len(close) == 8


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
