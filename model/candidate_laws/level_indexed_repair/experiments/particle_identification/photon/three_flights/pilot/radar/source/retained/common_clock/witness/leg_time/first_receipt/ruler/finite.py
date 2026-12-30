"""Two strictly nested pairs of credit intervals in the finite paid books."""

from bisect import bisect_left, bisect_right
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
C = run_path(str(HERE / "clock_read.py"))["G"]
F, R = 62737, 62742
chart = C["R"]["P"]


def word(raw, u):
    peers, inputs = chart["peers"](u), chart["inputs"](u, False)
    return [
        ("out", peers[x]) if x < 3 else ("in", inputs[x - 3])
        for x in bytes.fromhex(raw[str(u)])
    ]


def transfers(left, buyer, right, seller):
    issues = [j for j, e in enumerate(left) if e == ("out", buyer)]
    receipts = [j for j, e in enumerate(right) if e == ("in", seller)]
    return dict(zip(issues, receipts, strict=True))


def brackets(raw):
    f, r = word(raw, F), word(raw, R)
    fc = [i for i, (d, _) in enumerate(f) if d == "in"]
    rc = [i for i, (d, _) in enumerate(r) if d == "in"]
    fr, rf = transfers(f, R, r, F), transfers(r, F, f, R)
    returns = list(rf)
    observations = []
    for send, next_send in zip(fr, list(fr)[1:]):
        a, b = fr[send], fr[next_send]
        j = bisect_right(returns, a)
        k = bisect_left(fc, send)
        if j == len(returns) or not k:
            continue
        back = returns[j]
        first, middle, last = fc[k - 1], rf[back], fc[bisect_left(fc, next_send) - 1]
        inner = rc[bisect_right(rc, a)]
        if not (first < send < middle < last < next_send and a < inner < back < b):
            continue

        def count(credits, x, y):
            return bisect_right(credits, y) - bisect_right(credits, x)

        shape = (
            count(fc, first, middle),
            count(rc, a, inner),
            count(fc, middle, last),
            count(rc, inner, b),
        )
        if shape == (1, 1, 2, 2):
            # Each boundary is linked by a matching F->R, R->F or F->R payment.
            observations.append(
                (first + 1, middle + 1, last + 1, a + 1, inner + 1, b + 1)
            )
    return observations


def main():
    count = total = 0
    for name in ("reports.json.gz", "long.json.gz", "feedback/source/source.json.gz"):
        for key, raw in C["load"](HERE / name).items():
            rows = brackets(raw.get("pages", raw))
            assert len(rows) >= 127
            count += 1
            total += len(rows)
            print(key, len(rows), "first F and R entries", rows[0])
    assert count == 17 and total == 8560


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
