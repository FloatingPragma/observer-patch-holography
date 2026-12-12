"""Reweight one fixed set of Level 13 held-code counts, retaining published decimals."""

from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path

LAW = Path(__file__).resolve().parents[3]
PINS = {
    "openwave/row_12/results.json": "fedd03b7ed600390fbe256523cde1749a4ccbe07643708b5ca008b137eab2337",
    "openwave/row_12/relative_charge.py": "b7e7fa3e7a316ed55d2424bf08df9676722edc13c19a6e933ed80ce6cd9165bb",
    "experiments/neutral_current/q_projection.py": "5de55923f2518f8491e162d03ce5bfce701a6042d4ed339a04d8fa231dead6e8",
}


def contrasts(panel, weights):
    n = panel["counts_12_ports_by_2_signs_by_4_diagonal_blades"]
    k = panel["positive_counts_same_order"]
    if sum(sum(row) for port in n for row in port) != 5_754_762:
        raise ValueError("Wrong cohort")

    def difference(p, j):
        return F(k[p][0][j], n[p][0][j]) - F(k[p][1][j], n[p][1][j])

    return tuple(
        sum(w * difference(p, j) for p, w in enumerate(weights)) for j in range(4)
    )


def replay():
    for path, digest in PINS.items():
        if sha256((LAW / path).read_bytes()).hexdigest() != digest:
            raise ValueError(f"Changed input {path}")
    data = json.loads((LAW / "openwave/row_12/results.json").read_text(), parse_float=F)
    panel = data["level13"]
    q = data["electric_weights_in_source_frame"]
    y = contrasts(panel, [F(1, 12)] * 12)
    full = contrasts(panel, q)
    print("alpha  weak contrast  colour ratios (levels 0, 1, 2)")
    for a in (F(0), F(1, 2), F(1), F(3)):
        observed = contrasts(panel, [(1 - a) / 12 + a * w for w in q])
        expected = tuple(u + a * (v - u) for u, v in zip(y, full, strict=True))
        if observed != expected:
            raise ValueError("Failed affine reconstruction")
        # The ideal weak difference vanishes at a=0. Do not divide by noise.
        ratios = [sum(observed[i:3]) / observed[3] for i in range(3)] if a else []
        if a == 1 and [round(r, 7) for r in ratios] != [
            r["estimate"] for r in panel["ratios"]
        ]:
            raise ValueError("Published ratios differ")
        cells = "  ".join(f"{float(r):.6f}" for r in ratios)
        print(f"{str(a):>5}  {float(observed[3]):13.8f}  {cells or 'uncalibrated'}")

    intervals = [r["simultaneous_95_interval"] for r in panel["ratios"]]
    low, high = max(i[0] for i in intervals), min(i[1] for i in intervals)
    if not 0 < low < F(1, 3) < high < F(1, 2):
        raise ValueError("Changed common ratio interval")
    print(f"Common ratio from printed intervals [{float(low):.7f}, {float(high):.7f}]")
    print("Conditional alpha", *(f"{float(5 / (6 * r + 3)):.8f}" for r in (high, low)))


if __name__ == "__main__":
    replay()
