"""Independent rational bounds using stored three-port readings and held electric pulses."""

from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path

HERE = Path(__file__).parent


def gain_intervals():
    pulse = (HERE.parent / "released_kernel/records.json").read_bytes()
    assert (
        sha256(pulse).hexdigest()
        == "87f4ae29ad67798d9cbb63aefc171aeeafb5f4d36eb7ce6b191d5202126e5019"
    )
    bank = json.loads(pulse)
    d = json.loads((HERE / "records.json").read_bytes())
    assert d["provenance"]["manifest_sha256"] == bank["manifest_sha256"]
    unit = d["denominator"]
    assert unit == bank["unit"] == 10**12
    assert bank["pairs"] == [d["endpoints"][i] for i in d["pairs"]]
    intervals = []
    for (a, b, r), *arms in zip(
        d["settings"], *(case["masks"] for case in d["cases"].values()), strict=True
    ):
        # At field age j every earlier command enters through its net displacement.
        T = 64 if r else 2
        pulse_sum = sum(
            bank["impulses"][j][b][a] * (-1) ** (((T - j - 1) * 2 * r) // T)
            for j in range(T)
        )
        base = F(2 * abs(pulse_sum), 3 * unit)
        err = F(T, 3 * unit)
        assert base > err
        for arm in arms:
            (u, x), (v, y) = [(2 * m - unit, neg - pos) for m, pos, neg in arm]
            assert min(u * u + x * x, v * v + y * y) * 100 > 81 * unit**2
            dot, det = u * v + x * y, x * v - u * y
            assert dot > 0 and det * pulse_sum > 0 and abs(det) * 10 < dot
            t = F(abs(det), dot)
            short = sum((-1) ** n * t ** (2 * n + 1) / (2 * n + 1) for n in range(6))
            # atan truncation and perturbation of two complex signals by sqrt(2)/unit.
            lo, hi = short - F(4, unit), short + t**13 / 13 + F(4, unit)
            intervals.append((lo / (base + err), hi / (base - err)))
    assert len(intervals) == 15
    largest = max(abs(12 * x - 1) for pair in intervals for x in pair)
    assert largest < F(3, 10**9)
    assert all(a <= F(1, 12) <= b for a, b in intervals)
    return float(largest)


if __name__ == "__main__":
    print(
        "Maximum relative departure allowed by stored probability and pulse rounding",
        gain_intervals(),
    )
