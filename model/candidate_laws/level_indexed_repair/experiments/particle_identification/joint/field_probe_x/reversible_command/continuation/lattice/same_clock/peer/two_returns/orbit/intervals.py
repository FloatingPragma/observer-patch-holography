"""Time three issue gaps using inter-issue spans, if duration and delay transfer."""

from collections import Counter
from fractions import Fraction
from itertools import product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
READ = run_path(str(HERE / "read.py"))
PAIRS = (
    (13, 10, 36, 38, "01245", "12450", ("45201", "4520", "4512", "51204", "5014")),
    (14, 11, 54, 51, "01235", "23401", ("52014", "5204", "5124", "45012", "4501")),
)


def spans(words, chart, sender, receiver):
    """Code at the matched payment included. Next such code excluded."""

    def cut(u, code):
        page = bytes.fromhex(words[str(u)])
        at = [i for i, k in enumerate(page) if k == code]
        assert len(at) >= 104
        return [
            "".join(str(n) for n in page[i:j])
            for i, j in zip(at[:103], at[1:104], strict=True)
        ]

    return cut(sender, chart[sender][0].index(receiver)), cut(
        receiver, 3 + chart[receiver][1].index(sender)
    )


def contrast(values):
    a, b, c, d, e = values
    return 2 * a - b - c + d - e


def check():
    for lab, row in zip(READ["archive"]("odd"), PAIRS, strict=True):
        p, h, d, s, x, f, y = lab["sites"]
        chart = {int(u): v for u, v in lab["chart"].items()}
        run = lab["runs"]["00f"]
        a, b, i, j, pc, dc, expected = row
        sent, received = spans(run["words"], chart, p, f)
        paid, arrived = spans(run["words"], chart, d, f)
        assert [sent[t - 1] for t in (a, b, b + 1)] == [pc] * 3
        assert [paid[t - 1] for t in (i, j)] == [dc] * 2
        observed = (
            received[a - 1],
            received[b - 1],
            received[b],
            arrived[i - 1],
            arrived[j - 1],
        )
        assert observed == expected
        for issue, receipt in ((8, 8), (12, 4)):
            durations = [
                sum(issue if code < "3" else receipt for code in span)
                for span in observed
            ]
            assert contrast(durations) == 3 * issue
            assert all(
                durations[x] - durations[y] == issue
                for x, y in ((0, 1), (0, 2), (3, 4))
            )
        for hi, lo, code in ((0, 1, "1"), (0, 2, "0"), (3, 4, "2")):
            assert Counter(observed[hi]) == Counter(observed[lo]) + Counter(code)
        assert [contrast([w.count(code) for w in observed]) for code in "012345"] == [
            1,
            1,
            1,
            0,
            0,
            0,
        ]

        # Bound the signed sum of differences in one-way arrival times.
        # Define separate variables for each transfer. Repeated marks are shared.
        marks = [(p, a), (p, b), (p, b + 1), (d, i), (d, j)]
        keys = sorted({(u, t + k) for u, t in marks for k in (0, 1)})

        def changes(bits):
            delay = dict(zip(keys, bits, strict=True))
            return contrast([delay[u, t + 1] - delay[u, t] for u, t in marks])

        # The linear form on a cube achieves its extrema at vertices.
        values = {changes(bits) for bits in product(range(2), repeat=len(keys))}
        assert max(values) == -min(values) == 5

        if f == 1727667:
            # Distinct from the calibration spans. Check the reversal itself.
            assert chart[f][0] == [d, y, p] and chart[f][1] == [y, d, p]
            assert [arrived[t - 1] for t in (26, 28)] == ["45012", "4520"]
            for t in (26, 28):
                assert sent[t - 1].startswith("0123") and paid[t - 1].startswith("234")
            assert chart[p][1][0] == f and chart[d][1][1] == f
    return Fraction(24, 5), Fraction(36, 5)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check())
