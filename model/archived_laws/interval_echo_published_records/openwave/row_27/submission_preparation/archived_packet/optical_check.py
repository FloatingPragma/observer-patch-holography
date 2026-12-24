"""Independent Python-only counter replay for the held conical image claim."""

from cmath import phase, rect
from fractions import Fraction
from gzip import decompress
import json
from math import acos, copysign, degrees, exp, fsum, pi, sqrt
from pathlib import Path


def require(ok):
    if not ok:
        raise ValueError("The optical receipt failed a control")


def split(bank, speed):
    # Input is one centre and its six neighbours. Detect the first positive
    # lobe, then retain only the two odd spatial moments about its axis.
    raw = list(zip(*bank, strict=True))
    require(len(raw) == 7 and len(raw[0]) == 900)
    k = [exp(-2 * j * j / 49) for j in range(-14, 15)]
    norm = fsum(k) * 10**10

    def smooth(row):
        row = (0,) * 14 + row + (0,) * 14
        return [
            fsum(a * b for a, b in zip(k, row[i : i + 29], strict=True)) / norm
            for i in range(900)
        ]

    y, *side = map(smooth, raw)
    peak = next(
        j for j in range(1, 899) if y[j] > max(0.00003, y[j - 1]) and y[j] >= y[j + 1]
    )
    require(22 <= peak < 881)
    dirs = [rect(1, (2 + j) * pi / 3) for j in range(6)]

    def moment(i, weights):
        return sum(w * (r[i] - y[i]) for w, r in zip(weights, side, strict=True))

    vector = sum(
        moment(j, dirs) * (y[j + 1] - y[j - 1]) for j in range(peak - 6, peak + 4)
    )
    axis = round(6 * phase(vector) / pi)
    projected = [d * rect(1, -axis * pi / 6) for d in dirs]
    u = [moment(t, [v.imag for v in projected]) for t in range(900)]
    ix = next((j for j, x in enumerate(u) if abs(x) > 1e-5), None)
    if ix is None:
        return None
    require(peak + 1 < ix < 895)
    p = q = 0.0
    for j in range(ix - 1, ix + 4):
        du = (u[j + 1] - u[j - 1]) / 2
        p += du * moment(j, [(v * v).imag for v in projected])
        q += du**2
    require(q > 0 and abs(2 * speed * p) <= q)
    return copysign(degrees(acos(2 * speed * p / q)), u[ix])


def main():
    file = Path(__file__).with_name("data") / "seam-ports.json.gz"
    receipt = json.loads(decompress(file.read_bytes()))
    for m, chart in zip((5, 6), receipt["survey"], strict=True):
        require(abs(sum(x["step"] for x in chart["turns"])) == m)
        lo, hi = map(Fraction, chart["ratio"])
        require([j for j in range(1, 7) if lo <= Fraction(6, j) <= hi] == [m])
    for b in (30, 60):
        raw = receipt["apertures"][str(b)]
        value = split(raw[0], 1 / sqrt(6))
        predicted = copysign(30, 360 - b - sqrt(3) * 180)
        require(len(raw) == 3 and value is not None and abs(value - predicted) < 3)
        require(all(split(x, 1 / sqrt(6)) is None for x in raw[1:]))
        print(
            f"Offset {b}, signed split {value:.4f} degrees, two ordinary controls silent"
        )
    print("HOLD. The split alone supplies no gravitational delay or mass source.")


if __name__ == "__main__":
    main()
