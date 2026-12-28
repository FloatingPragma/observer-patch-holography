"""Score all pole exposures, rotated alternatives, fixed templates and controls."""

import argparse
from fractions import Fraction
import gzip
from hashlib import sha256
from itertools import product
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
PARENT = HERE / "patch-books.json.gz"
DONORS = ("5", "25", "27", "128")
POLES = ((0, 1), (2, 3), (0, 2), (1, 3), (0, 3), (1, 2))
WORDS = ("00", "11", "01", "10")


def pole_rates(q):
    return [Fraction(q[i] + q[j], 2) for i, j in POLES]


def score(q, bit):
    probabilities = pole_rates(q)[:4]
    return sum(p if w[bit] == "0" else 1 - p for w, p in zip(WORDS, probabilities)) / 4


def first_frame(books):
    r = books["0"]
    after = bytes.fromhex(r["words"])
    i, w = next((j, v) for j, v in enumerate(after) if (v & 7) >= 3)
    slot = (w & 7) - 3
    source = r["priority"][slot]
    sender = books[str(source)]
    door = sender["near"].index(0)
    ordinal = sender["sent"][door] + 1
    assert ordinal == r["received"][slot] + 1
    peer_debit = next(v for v in bytes.fromhex(sender["words"]) if (v & 7) == door)
    assert (peer_debit >> 3) == (w >> 3)
    return dict(
        payer=source,
        side=door,
        ordinal=ordinal,
        entry=r["entry"] + i + 1,
        credit=r["credit"] + 1,
        retained5=r["retainedBeaCredit"][0],
        word=w,
    )


def discriminate(rows, bit, covered=None):
    plus, negative = ((0, 3), (1, 2))[bit]
    for field in ("retained5", "credit", "ordinal"):
        if covered == field:
            continue
        a, b = rows[plus][field], rows[negative][field]
        if a != b:
            return field, [int(abs(r[field] - a) < abs(r[field] - b)) for r in rows]
    return "no separating anchor", [0] * 4


def main():
    raw = PARENT.read_bytes()
    held = json.loads(gzip.decompress((HERE / "held-books.json.gz").read_bytes()))
    assert sha256(raw).hexdigest() == held["parentSHA256"]
    old = json.loads(gzip.decompress(raw))["1478"]
    axes = []
    for path, signs in (("12/3", {1893, 1895}), ("0/12", {1898}), ("42/40", {1893})):
        marks = [first_frame(old["branches"][d][path])["retained5"] for d in DONORS]
        axes.append([int(x in signs) for x in marks])
    assert axes == [[1, 1, 0, 0], [1, 0, 1, 0], [1, 0, 0, 1]]
    for i, q in enumerate(axes):
        assert pole_rates(q) == [
            Fraction(1 if j == 2 * i else 0) if j // 2 == i else Fraction(1, 2)
            for j in range(6)
        ]
    for bit in (0, 1):
        assert max(score(q, bit) for q in product((0, 1), repeat=4)) == Fraction(3, 4)
    # Check the affine inverse on an affine basis. Equality there fixes it on
    # the whole four-probability space, including the unbiased section.
    signs = ((1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1))
    for q in (
        (0, 0, 0, 0),
        *tuple(tuple(int(i == j) for i in range(4)) for j in range(4)),
    ):
        p = pole_rates(q)
        coords = [p[2 * k] - p[2 * k + 1] for k in range(3)]
        bias = Fraction(sum(q), 4)
        assert all(
            q[i] == bias + sum(a * b for a, b in zip(signs[i], coords)) / 2
            for i in range(4)
        )
    optimal = []
    fresh = {}
    for bit, path in enumerate(("12+3@3", "0+3@5")):
        # An independently selected real X/Y run. For bit two change which
        # Y result is counted as positive. This construction also gives 3/4
        # for each individual pole and therefore attains the worst-cell bound.
        q = [Fraction(x + (y if bit == 0 else 1 - y), 2) for x, y in zip(*axes[:2])]
        rates = pole_rates(q)[:4]
        assert all(
            (p if w[bit] == "0" else 1 - p) == Fraction(3, 4)
            for p, w in zip(rates, WORDS)
        )
        optimal.append([str(p) for p in rates])
        rows = []
        for d in DONORS:
            enrolled = held["branches"][d][path]
            frame = first_frame(enrolled["books"])
            assert enrolled["first"] == frame
            rows.append(frame)
        field, sign = discriminate(rows, bit)
        muted, alternate = discriminate(rows, bit, covered=field)
        fresh[path] = dict(
            receipts=rows,
            calibrationField=field,
            donorOutcomes=sign,
            polePositive=list(map(str, pole_rates(sign)[:4])),
            success=str(score(sign, bit)),
            coveredFieldRead=muted,
            coveredSuccess=str(score(alternate, bit)),
        )
    return dict(
        priorAxes=axes,
        equalEnrollmentPositive=optimal,
        newQueries=fresh,
        newExposures=8,
        analyzerUnitsPerExposure=4,
        maxRotatedSuccess="3/4",
        ideal="(2+sqrt(2))/4",
        minimumWorstPoleError="(sqrt(2)-1)/4",
    )


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--record", action="store_true")
    opts = ap.parse_args()
    data = main()
    dest = HERE / "comparison.json"
    raw = json.dumps(data, indent=2) + "\n"
    if opts.record:
        dest.write_text(raw)
    else:
        assert dest.read_text() == raw
    for k, x in data["newQueries"].items():
        print(
            k,
            x["calibrationField"],
            x["donorOutcomes"],
            x["success"],
            "covered",
            x["coveredFieldRead"],
            x["coveredSuccess"],
        )
