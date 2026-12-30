"""Two measured counts recover one additive contrast; a third resolves three inputs."""

from fractions import Fraction as F
from pathlib import Path
from runpy import run_path
import gzip
import json

HERE = Path(__file__).resolve().parent
CENTRE = HERE.parent
OLD = run_path(str(CENTRE / "continuous_read.py"))
R, WORK, READERS = OLD["R"], OLD["WORK"], OLD["READERS"]
P, Y, B = WORK[:3]
N = OLD["N"]
CASES = {
    "parked": {},
    "P": {P: 1},
    "Y": {Y: 1},
    "B": {B: 1},
    "three P": {P: 3},
    "B and Y": {B: 1, Y: 1},
}


def weights():
    # A third harmonic column, scaled by 3960, for only the P-to-N tickets.
    h = (1799, 709, 728, 328, 385, 275, 152, 112, 71, 61)
    # Site order follows the five pairs in the original contact chart.
    gain = dict(zip(WORK, h, strict=True)) | {N: 3960}
    assert all(3 * gain[u] == sum(gain.get(v, 0) for v in R["EDGES"][u]) for u in WORK)
    return gain


def end_offset(case, window):
    # The first existing receiver supplies the working-hand offset from its
    # own probe word, with the alternative N-counter harmonic prices.
    v, _, pilot = READERS[0]
    marker = bytes([R["SLOT"](pilot, v)])
    words = bytes.fromhex(case["pages"][str(v)]).split(marker)
    x = OLD["BASE"]["read"](0, (marker.join(words[window]) + marker).hex())
    h = weights()
    places = OLD["BASE"]["C"]["UNITS"]
    return sum(
        h[u] - h.get(w, 0) for u in WORK for w in R["EDGES"][u][: x // places[u] % 3]
    )


def incomes(case):
    known = R["FAR"]
    # W pays N exactly once at guide contact seven. N receives no other
    # non-P ticket. It is a local origin for the count, independent of the
    # number of earlier P payments or of either other receiver's clock.
    o = bytes.fromhex(case["pages"][str(N)])
    arriving = R["SLOT"](R["G"]["GUIDE"][6], N)
    in_slot = R["SLOT"](P, N)
    before, after = o.split(bytes([arriving]))
    assert all(v == in_slot for v in before + after)
    pulse = len(after)
    a, b = [
        OLD["income"](i, case["pages"][str(v)]) for i, (v, _, _) in enumerate(READERS)
    ]
    c8 = (
        3960 * pulse
        + end_offset(case, slice(387, -1))
        - end_offset(case, slice(2, 386))
        - 384 * weights()[known]
    )
    # c8 = 8 times the third 495-scale income.
    p, yv, bu = (
        F(-41 * a, 9240) - F(b, 105) + F(c8, 1320),
        F(a, 72) - F(b, 165) - F(c8, 3960),
        F(-71 * a, 27720) + F(34 * b, 1155) - F(c8, 3960),
    )
    return (p, yv, bu), (a, b, c8), F(32 * b - 43 * a, 1155)


def prediction():
    # Two source standards calibrate each proposed scalar. B is a held
    # science input. Neither calibration uses B or the third receiver.
    p, y, b = zip(OLD["GAIN"][0][:3], OLD["GAIN"][1][:3], strict=True)

    def stock(two, prices):
        a, b = two
        return (
            F(91 * b - 14 * a, 1155) * prices[0] + F(19 * a - 41 * b, 1155) * prices[1]
        )

    assert p == (41, 19) and y == (91, 14) and b == (32, 43)
    assert [stock(row, (-1, -3)) for row in (p, y, b)] == [-1, -3, 0]
    assert [stock(row, (F(1, 2), F(1, 2))) for row in (p, y, b)] == [
        F(1, 2),
        F(1, 2),
        1,
    ]


def main():
    prediction()
    with gzip.open(HERE / "books.json.gz") as stream:
        data = json.load(stream)
    original = R["M"]["load"](CENTRE / "books.json.gz")
    archived = R["M"]["load"](CENTRE / "continuous.json.gz")
    assert set(data) == {"1/5", "-1/6"}
    deck = json.loads((HERE / "replay.json").read_text())
    assert deck["id"] == "three-source-paid-income" and deck["rows"] == [
        "OW-01",
        "OW-12",
    ]
    assert [[v["value"] for v in frame["values"]] for frame in deck["frames"]] == [
        ["32, 43", "0 or +1"],
        ["5397", "1437"],
        ["3, 0, 0", "0, 1, 1"],
    ]
    for key, sample in data.items():
        assert set(sample) == set(CASES)
        anchor = original[key]
        width = int(key[-1])
        for label, extras in CASES.items():
            case = sample[label]
            OLD["bilateral"](case, anchor, width, (7, True, extras))
            num, vals, work = incomes(case)
            assert list(num) == [extras.get(u, 0) for u in (P, Y, B)]
            assert work == -num[0] - 3 * num[1]
            columns = ((41, 19, 1799), (91, 14, 709), (32, 43, 728))
            assert vals == tuple(
                sum(inputs * x for inputs, x in zip(num, row, strict=True))
                for row in zip(*columns, strict=True)
            )
            if label in ("three P", "B and Y", "parked"):
                k = {"three P": "three", "B and Y": "other", "parked": "empty"}[label]
                assert all(
                    case[t] == archived[key]["trials"][k][t]
                    for t in ("pages", "start", "prep", "path")
                )
            print(key, label, vals, num, "two-receiver signed arithmetic", work)
        pair = [sample[n]["pages"] for n in ("three P", "B and Y")]
        assert all(pair[0][str(u)] == pair[1][str(u)] for u, _, _ in READERS)
        assert pair[0][str(N)] == pair[1][str(N)] + bytes([R["SLOT"](P, N)]).hex()


if __name__ == "__main__":
    assert __debug__
    main()
