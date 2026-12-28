"""Read the two observer tapes and forecast outward probability transport from earlier work."""

import argparse
from base64 import b64decode
from fractions import Fraction as F
import json
from pathlib import Path
import sys
import zlib

HERE = Path(__file__).resolve().parent
CANDIDATE = HERE.parents[1]
sys.path.insert(0, str(CANDIDATE / "openwave/chamber"))
from read import decode  # noqa: E402

G = 2**23 - 1
M = 1024
T = F(1, 8192)
TAU = F(1, 16384)
# Absolute error margin allows numerical propagation before conversion.
ENERGY_ERROR = T**4 * M**5 / 288 + F(3, 2 * G) / T + F(1, 10**6)
CURRENT_ERROR = (2 * M * TAU) ** 4 * M / 288 + F(3, 2 * G) / TAU + F(1, 10**6)
CUTS = (32, 64)
KICKS = (8, -8, 64, -64)


def product(a, b):
    corners = [x * y for x in a for y in b]
    return min(corners), max(corners)


def ratio(a, b):
    assert b[0] * b[1] > 0
    return product(a, (1 / b[1], 1 / b[0]))


def twice_cosine(x):
    assert x[0] > 0
    return tuple(2 * v * v - 1 for v in x)


def work_map(book, settings):
    words = decode(book)
    e = {
        q: F(8 * words[2 * i + 1] - words[2 * i], 3 * G * T)
        for i, q in enumerate(settings)
    }
    works = {}
    for q in settings:
        if q > 0:
            middle = (e[q] + e[-q]) / 2 - e[0]
            works[q] = [middle - 2 * ENERGY_ERROR, middle + 2 * ENERGY_ERROR]
    return works


def original():
    stored = json.loads((CANDIDATE / "openwave/chamber/books.json").read_bytes())
    return next(
        a for a in stored["arms"] if a["level"] == 202 and a["label"] == "original"
    )


def forecast():
    arm = original()
    train = [int(s.split("/")[1]) for s in arm["settings"] if s.startswith("bound/")]
    assert train == [0, 8, -8, 16, -16, 24, -24]
    a = work_map(arm["books"]["Ada"], train)
    assert a == work_map(arm["books"]["Bea"], train)
    x = tuple(v / 2 - 1 for v in ratio(a[16], a[8]))
    c2 = twice_cosine(x)
    c4 = twice_cosine(c2)
    current = product((8, 8), product(x, product(c2, c4)))
    work = a[8]
    for c in (x, c2, c4):
        work = product(work, tuple(2 * (1 + v) for v in c))
    return dict(
        originalWork=a,
        cosine=x,
        predictedWork64=work,
        predictedCurrentRatio=current,
        minimumConvexWork=6 * a[24][0] - 5 * a[16][1],
    )


def clock(book):
    data = zlib.decompress(b64decode(book["compactBook"]))
    for entries, credits in [
        ("sampleEntries", "sampleCredits"),
        ("wordCompleteEntries", "wordCompleteCredits"),
    ]:
        prior = 0
        credit = 0
        for pos, stamp in zip(book[entries], book[credits], strict=True):
            credit += sum(k >= 3 for k in data[prior:pos])
            prior = pos
            assert credit == stamp
    return dict(sample=book["sampleCredits"], read=book["wordCompleteCredits"])


def decoded(book, predicted, initial):
    values = decode(book)
    assert len(values) == 26
    work = work_map(book, [0, 8, -8, 64, -64])
    sign = -1 if initial == "alternating" else 1
    expected = product(predicted["predictedWork64"], (sign, sign))
    assert max(expected[0], work[64][0]) <= min(expected[1], work[64][1])
    if initial == "original":
        assert work[64][1] < predicted["minimumConvexWork"]
        assert max(work[8][0], predicted["originalWork"][8][0]) <= min(
            work[8][1], predicted["originalWork"][8][1]
        )
    cuts = {}
    for i, cut in enumerate(CUTS):
        start = 10 + i * 8
        currents = {}
        for j, q in enumerate((8, 64)):
            pos, halfpos, neg, halfneg = values[start + 4 * j : start + 4 * j + 4]
            v = F(8 * (halfpos - halfneg) - (pos - neg), 6 * G * TAU)
            currents[q] = (v - CURRENT_ERROR, v + CURRENT_ERROR)
        observed = ratio(currents[64], currents[8])
        theory = predicted["predictedCurrentRatio"]
        assert max(observed[0], theory[0]) <= min(observed[1], theory[1])
        assert (
            (currents[8][0] > 0 and currents[64][1] < 0)
            if sign == 1
            else (currents[8][1] < 0 and currents[64][0] > 0)
        )
        predicted_current = product(currents[8], theory)
        assert max(predicted_current[0], currents[64][0]) <= min(
            predicted_current[1], currents[64][1]
        )
        cuts[cut] = dict(
            currents=currents,
            ratio=observed,
            predictedHighCurrent=predicted_current,
            populations=values[start : start + 8],
        )
    e0 = F(8 * values[1] - values[0], 3 * G * T)
    return dict(
        zero=(e0 - ENERGY_ERROR, e0 + ENERGY_ERROR),
        work=work,
        apertures=cuts,
        clock=clock(book),
    )


def public_numbers(obj):
    if isinstance(obj, F):
        return float(obj)
    if isinstance(obj, dict):
        return {str(k): public_numbers(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [public_numbers(v) for v in obj]
    return obj


def inspect(books):
    p = forecast()
    result = {}
    for name, arm in books.items():
        report = {who: decoded(book, p, name) for who, book in arm["books"].items()}
        for key in ("zero", "work", "apertures"):
            assert report["Ada"][key] == report["Bea"][key]
        result[name] = dict(
            zero=report["Ada"]["zero"],
            work=report["Ada"]["work"],
            apertures=report["Ada"]["apertures"],
            clocks={who: d["clock"] for who, d in report.items()},
            paid=arm["paid"],
        )
    one, shift = result["original"], result["shifted +3"]
    assert one["apertures"] == shift["apertures"]
    delta = (shift["zero"][0] - one["zero"][1], shift["zero"][1] - one["zero"][0])
    assert 0 < delta[0] <= 3 <= delta[1]
    for q in (8, 64):
        a, b = one["work"][q], shift["work"][q]
        assert max(a[0], b[0]) <= min(a[1], b[1])
    return public_numbers(
        dict(
            referenceShift=delta,
            forecast=p,
            currentError=CURRENT_ERROR,
            energyError=ENERGY_ERROR,
            arms=result,
        )
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--forecast", action="store_true")
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    data = (
        public_numbers(forecast())
        if args.forecast
        else inspect(json.loads((HERE / "books.json").read_bytes()))
    )
    file = HERE / ("forecast.json" if args.forecast else "readings.json")
    if args.record:
        file.write_text(json.dumps(data, indent=2) + "\n")
    else:
        assert data == json.loads(file.read_bytes())
    print(json.dumps(data.get("forecast", data)))
