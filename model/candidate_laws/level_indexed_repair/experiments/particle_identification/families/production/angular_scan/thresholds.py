"""Recover successive mass intervals from six inclusive, normalized pair yields."""

from fractions import Fraction as F
from pathlib import Path
from runpy import run_path

PARENT = run_path(str(Path(__file__).resolve().parents[1] / "count.py"))
response_squared = PARENT["response_squared"]
sqrt_bounds = PARENT["sqrt_bounds"]


def mass_at(yield_value, energy):
    """Rational enclosure of the inverse of the unit-species Born response."""
    lo, hi = F(0), energy / 2
    if yield_value == 0:
        return hi, hi
    if yield_value == 1:
        return lo, lo
    assert 0 < yield_value < 1
    for _ in range(60):
        mid = (lo + hi) / 2
        if response_squared(mid, energy) > yield_value**2:
            lo = mid
        else:
            hi = mid
    return lo, hi


def extract(working, check, energy, known):
    count = len(known) + 1
    # The lower contribution at twice the energy has square 243/256.
    if working[0] <= count - 1 or check[1] ** 2 >= (count + 1) ** 2 * F(243, 256):
        raise ValueError(
            "The measured limits do not certify the next open-channel count."
        )
    low, high = working
    for m_low, m_high in known:
        low -= sqrt_bounds(response_squared(m_low, energy))[1]
        high -= sqrt_bounds(response_squared(m_high, energy))[0]
    low, high = max(F(0), low), min(F(1), high)
    if low > high:
        raise ValueError("Inconsistent residual pair yield.")
    return mass_at(high, energy)[0], mass_at(low, energy)[1]


def main():
    # Illustrative inputs, rounded to 0.001 with simultaneous absolute
    # error 0.010 per reading. The inverse receives only these readings
    # and the energy settings. Reference mass inputs are used afterwards.
    scans = [
        (F(3, 2), "0.902", "0.995"),
        (F(300), "1.886", "1.994"),
        (F(4000), "2.640", "2.984"),
    ]
    error = F(1, 100)
    bounds = []
    for energy, working, check in scans:
        limits = [(F(v) - error, F(v) + error) for v in (working, check)]
        bounds.append(extract(*limits, energy, bounds))
    reference = run_path(str(Path(__file__).resolve().parents[2] / "flags/aliases.py"))[
        "masses"
    ]
    for (lo, hi), m in zip(bounds, reference, strict=True):
        assert lo <= m <= hi
        print(f"Recovered rest energy interval: {float(lo):.9f} to {float(hi):.9f} MeV")
    for energy, working, check in scans:
        for e, target in ((energy, working), (2 * energy, check)):
            forecast = [sqrt_bounds(response_squared(m, e)) for m in reference]
            assert (
                F(target) - error
                <= sum(v[0] for v in forecast)
                <= sum(v[1] for v in forecast)
                <= F(target) + error
            )
    for (lo, hi), (old_lo, old_hi) in zip(bounds[1:], bounds):
        assert lo > old_hi
        print(
            f"Successive mass ratio: {float(lo / old_hi):.7f} to {float(hi / old_lo):.7f}"
        )
    try:
        extract((F(1), F(1)), (F(2), F(2)), F(3), [])
    except ValueError:
        pass
    else:
        raise AssertionError("Failed to retain an unresolved count.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
