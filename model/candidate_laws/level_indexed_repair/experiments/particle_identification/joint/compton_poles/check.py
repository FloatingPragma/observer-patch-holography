"""Check a six-pole Compton comparison against the bounded Level 202 receipt books."""

from fractions import Fraction as F
import gzip
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path


POLARIZATION = Path(__file__).resolve().parents[2] / "photon" / "polarization"
SOURCE = run_path(str(POLARIZATION / "score.py"))
POLES = ((0, 1), (2, 3), (0, 2), (1, 3), (0, 3), (1, 2))


def masks_from_receipts():
    raw = (POLARIZATION / "patch-books.json.gz").read_bytes()
    with gzip.open(POLARIZATION / "held-books.json.gz", "rt") as stream:
        held = json.load(stream)
    assert sha256(raw).hexdigest() == held["parentSHA256"]
    branches = json.loads(gzip.decompress(raw))["1478"]["branches"]
    donors = ("5", "25", "27", "128")
    assert donors == SOURCE["DONORS"] and POLES == SOURCE["POLES"]
    frame = SOURCE["first_frame"]  # Matches the debit to observer 0's first receipt.
    masks = []
    for path, marks in (("12/3", {1893, 1895}), ("0/12", {1898})):
        masks.append(
            tuple(int(frame(branches[d][path])["retained5"] in marks) for d in donors)
        )
    credits = []
    for donor in donors:
        row = held["branches"][donor]["12+3@3"]
        first = frame(row["books"])
        assert first == row["first"]
        credits.append(first["credit"])
    assert credits == [1913, 1912, 1912, 1912]
    masks.append(tuple(int(c == 1913) for c in credits))
    masks.append(
        (0, 0, 0, 0)
    )  # Supplied disabled readout, with all enrollments retained.
    assert masks[:3] == [(1, 1, 0, 0), (1, 0, 1, 0), (1, 0, 0, 0)]
    return masks


def mix(masks, weights):
    return tuple(
        F(sum(w * m for w, m in zip(weights, column)), sum(weights))
        for column in zip(*masks)
    )


def pole_yields(q):
    return tuple(F(q[i] + q[j], 2) for i, j in POLES)


def main():
    masks = masks_from_receipts()
    q = mix(masks, (22, 34, 28, 11))
    assert tuple(v * 95 for v in q) == (84, 22, 34, 0)
    actual = pole_yields(q)

    r, sin_squared, baseline = F(2, 3), 1, F(35, 95)
    analyzing_power = sin_squared / (r + 1 / r - sin_squared)
    cos2phi, sin2phi = F(3, 5), F(4, 5)
    assert analyzing_power == F(6, 7) and cos2phi**2 + sin2phi**2 == 1
    projection = (cos2phi, -cos2phi, sin2phi, -sin2phi, 0, 0)
    prediction = tuple(baseline * (1 + analyzing_power * v) for v in projection)
    assert tuple(v * 95 for v in prediction) == (53, 17, 59, 11, 35, 35)
    assert tuple(v * 95 for v in actual) == (53, 17, 59, 11, 42, 28)

    # Both identities are linear, so their four coefficient tests suffice.
    for donor in range(4):
        basis = tuple(int(i == donor) for i in range(4))
        xp, xm, yp, ym, zp, zm = pole_yields(basis)
        assert xm + ym - zm == basis[3] and xp + xm == yp + ym == zp + zm
    deficit = prediction[5] - prediction[1] - prediction[3]
    assert deficit == F(7, 95)
    assert actual[5] == prediction[1] + prediction[3]
    minimax = pole_yields(mix(masks, (80, 116, 28, 61)))
    assert max(abs(x - y) for x, y in zip(prediction, minimax)) == deficit / 3

    print("Pole order X+ X- Y+ Y- Z+ Z-")
    for label, values in (("Compton", prediction), ("Receipt mixture", actual)):
        print(label, tuple(int(v * 95) for v in values), "/ 95")
    print("Sharp uniform error with all six adjustable:", deficit / 3)


if __name__ == "__main__":
    main()
