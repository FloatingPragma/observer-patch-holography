"""Forecast the endpoint count from one committed intake at 3. See SEVEN.md."""

from fractions import Fraction as F
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
S = run_path(str(HERE / "seven.py"))
DIGEST = "f73a6e324e30cff6faa6feb83d661ca4f9c7037dcdcef7bde5a5e1ff8590f3c8"


def predict(trace):
    # Just one local reading. Receipt number, posting, count of 19, count of 40.
    assert trace[-1][:3] == [28, 70, 132]
    return trace[-1][3] + 15


def check():
    read = S["S"]["T"]["READ"]
    panels = read(HERE / "news.json.gz", DIGEST)
    source = read(HERE / "seven.json.gz", S["DIGEST"])
    assert len(panels) == 2
    for (key, *traces), (other, *rows) in zip(panels, source, strict=True):
        assert key == other and len(traces) == 7
        guesses = [predict(t) for t in traces]
        assert guesses == [150, 147, 147, 144, 144, 144, 144]
        assert [t[7][3] for t in traces] == [129, 129, 129, 126, 126, 129, 126]
        assert [t[10][3] for t in traces] == [132, 132, 132, 129, 129, 129, 129]
        assert traces[0][:-1] == traces[1][:-1] == traces[2][:-1]
        for trace, ((grants, start, *laps), reply), r in zip(
            traces, rows, guesses, strict=True
        ):
            assert start == [121, 122] and len(laps) == 104
            rev = key[0]
            W = S["W"]
            sim = W["Replay"](
                (start, [[0, 0]] * 8, S["C"]["HAND"], 1, [i % 2 for i in S["D"]]),
                rev,
                3,
                0,
                10,
                0,
            )
            sim.stock.update(dict(zip(S["SITES"], grants, strict=True)))
            word = S["event"](laps[0][0], 3)
            assert len(trace) == 14
            for i, (receipts, posting, left, right) in enumerate(trace, 1):
                assert (receipts, posting) == (2 * i, 5 * i)
                sim.step()
                sim.step()
                assert bytes(sim.words[3]) == word[:posting]
                for payer in (8, 10):
                    assert S["received"](word[:posting], rev, 3, payer) == i
                # Initial stamps are not present in the reduced recurrence.
                # Censor at the initial endpoint counts on both sides.
                assert [
                    max(v, t) for v, t in zip((left, right), start, strict=True)
                ] == [max(v, t) for v, t in zip(sim.known[3], start, strict=True)]
            assert all(tuple(map(len, raw)) == (198, r) for _, raw in laps)
            response = S["event"](reply[1], 3)
            assert S["DECODE"][response[17] >= 3, response[23] >= 3] == r
        print("Reversed priority", key[0], "receipt 28 predicts", guesses)
    # Interpolation weights at fixed radius from the two endpoint ratios.
    for values, weights in [
        ([F(r, 198) for r in (144, 147, 150)], (1, 1)),
        ([F(198, r) for r in (144, 147, 150)], (24, 25)),
    ]:
        a, b, c = values
        u, v = weights
        assert u * a + v * c == (u + v) * b
        assert min(min(values), 1 / max(values)) * F(23, 3) >= F(184, 33) > 3


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use assertions.")
    check()
