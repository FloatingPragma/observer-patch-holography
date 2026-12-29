"""Read three local work/charge panels on each archived translated packet."""

from fractions import Fraction
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
packet = run_path(str(HERE.parent / "read.py"))
charge = packet["OLD"]["CHARGE"]


def inspect():
    load = packet["load"]
    q, off = run_path(str(charge / "read.py"))["calibrate"](
        load(charge / "books.json.gz")
    )
    data = load(HERE.parent / "books.json.gz")
    ring, chart, rows = data["sites"][:6], data["chart"], data["rows"]
    starts = {}
    for i in (1, 3, 5):
        s, a, x, y = [ring[(i + j) % 6] for j in range(4)]
        m = 1 if q[x] % 3 == 1 else -1
        assert q[x] % 3 == m % 3 and q.get(y, 0) == 0
        reference = packet["panel"](rows[f"{i}/0/bypass"]["quiet"], chart)
        cuts = rows[f"{i}/0/both"]["science"]["cuts"]
        for step, (work, sign, clock) in enumerate(
            (
                ({x: 1}, {x: m % 3}, (1, 0)),
                ({y: 1}, {x: m % 3}, (1, 1)),
                ({x: 1}, {x: (-m) % 3, y: (-m) % 3}, (2, 1)),
            ),
            2,
        ):
            cut = cuts[step]
            assert packet["route"](cut["book"], s, chart) == [s, a, x, y, x][: step + 1]
            credit = tuple(
                sum(b >= 3 for b in bytes.fromhex(cut["book"].get(str(u), "")))
                for u in (x, y)
            )
            assert credit == clock and len(cut["panel"]) == 24
            observed = packet["difference"](
                packet["panel"](cut["panel"], chart), reference, q, off
            )
            assert observed[:2] == (work, sign)
        # With a zero forward increment, the two reverse integer increments
        # lead to different signed inventories and identical residue panels.
        for increment in (m, -2 * m):
            assert increment % 3 == q[x] % 3
            values = (m + increment, -increment)
            assert sum(values) == m and tuple(v % 3 for v in values) == ((-m) % 3,) * 2
        starts[x] = m
    assert list(starts.values()) == [1, -1, -1]
    # Sharpness at an arbitrary nonzero sign contrast, in exact arithmetic.
    d = Fraction(7, 3)
    W = Fraction(5, 8)
    P, N, p, n = W + d / 2, W - d / 2, -d / 4, d / 4
    residuals = (P - p - W, N - n - W, P - N - n, N - P - p)
    assert residuals == (3 * d / 4, -3 * d / 4, 3 * d / 4, -3 * d / 4)
    # Exercise the general inventory classification in cyclic target groups,
    # including groups with and without elements of order three.
    for modulus in range(2, 13):
        admissible = {
            (p, n)
            for p in range(modulus)
            for n in range(modulus)
            if (p - 2 * n) % modulus == (n - 2 * p) % modulus == 0
        }
        classified = {
            (p, (-p) % modulus) for p in range(modulus) if 3 * p % modulus == 0
        }
        assert admissible == classified
    return starts


def replay():
    starts = inspect()

    def frame(label, measurement, observer, clock, reading, pairs):
        return dict(
            label=label,
            substrate=measurement,
            observer=observer,
            clock=clock,
            reading=reading,
            values=[dict(label=k, value=str(v)) for k, v in pairs],
            evidence="README.md",
        )

    return dict(
        id="portable-packet-charge",
        rows=["OW-01"],
        title="Can sign and work alone define the charge of a travelling packet?",
        preparation="Three paid single-grant flights on the unpulsed Level 202 ring. Compare every branch against its settled bypass.",
        scope="Measured ternary valuations, local work, and an exact test of a common additive scalar meter. Electric charge and particle identity remain open.",
        frames=[
            frame(
                "Price the isolated arrival",
                "Source S pays A, which pays X.",
                "Only X reads both the entire ternary residue and one extra job at this cut.",
                "X has its first receipt; Y has none.",
                "The opposite translated preparations enroll both signs.",
                [("X and transported sign", f"{u}: {m:+d}") for u, m in starts.items()],
            ),
            frame(
                "Follow the same grant out and back",
                "X pays Y, then Y pays X without external funds.",
                "After the first payment all work is at Y while the sign stays at X. On the return the old sign appears with its opposite residue at both sites.",
                "The local (X, Y) credit pairs are (1, 0), (1, 1), then (2, 1).",
                "A localized positive becomes two negative residues while only one extra job is available in all.",
                [
                    ("Sites assayed at each cut", 24),
                    ("Priced cuts over three flights", 9),
                ],
            ),
            frame(
                "Test a portable scalar reading",
                "Allow a common nonlinear price for every combination of the local residue and the excess work.",
                "Conserving its total on the three actual cuts forces the two opposite packets to have equal scalar readings.",
                "Compare each successive pair of locally dated receipts to the first arrival on its own flight.",
                "A history-sensitive integer lift can instead assign (2, −1) or (−1, 2) to the same positive-packet return. A calibrated second-credit electric probe could distinguish these.",
                [("Minimum imbalance for two units of contrast", "1.5 units")],
            ),
        ],
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use assertions; --record is for a missing replay.")
    result = replay()
    dest = HERE / "replay.json"
    if sys.argv[1:] and not dest.exists():
        with dest.open("x") as f:
            f.write(json.dumps(result, indent=2, ensure_ascii=False) + "\n")
    assert json.loads(dest.read_text()) == result
    print(
        "Three local clocks, nine complete panels and two competing signed lifts verified."
    )
