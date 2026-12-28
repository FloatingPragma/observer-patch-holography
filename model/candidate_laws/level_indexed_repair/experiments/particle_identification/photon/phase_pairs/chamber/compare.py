"""Check a prospective aperture-to-chamber comparison from the two primary archives."""

from fractions import Fraction as F
import gzip
from itertools import product
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
PHOTON = HERE.parents[1]
OPTICAL = HERE.parents[3] / "energy_closure" / "optical_sum"
sys.path[:0] = [str(OPTICAL), str(OPTICAL.parent), str(PHOTON)]
from angular_aperture.read import decode as contacts  # noqa: E402
from readout import GAIN, NUMERICAL, clock, decode, original, slopes  # noqa: E402
from check import work_map  # noqa: E402


def aperture_rate():
    with gzip.open(PHOTON / "three_apertures" / "books.json.gz") as raw:
        source = json.load(raw)
    assert (source["source"], source["last"], source["terminal"], source["clock"]) == (
        1940,
        417,
        160,
        167,
    )
    rows = []
    for sector, direction in product(range(6), (1, -1)):
        hits = []
        for mask in range(8):
            issued, got = contacts(
                source["books"][f"{sector}/{direction}/{mask}"], source["rosters"]
            )
            assert issued[167] == [160] and got[160] in ([167], [417, 167])
            hits.append(int(got[160][0] == 417))
        rows.append(hits)
    q = F(1, len(rows))
    assert q == F(1, 12)
    assert [sum(col) * q for col in zip(*rows, strict=True)] == [
        mask.bit_count() * q for mask in range(8)
    ]
    # The three primary conditional single columns have disjoint support.
    assert all(sum(row[m] for m in (1, 2, 4)) <= 1 for row in rows)
    return q


def calibrations():
    optical = json.loads((OPTICAL / "books.json").read_bytes())["calibration"]
    energy = original()
    assert optical["level"] == energy["level"] == 202
    assert energy["settings"][:7] == [
        f"bound/{k}" for k in (0, 8, -8, 16, -16, 24, -24)
    ]
    readings = []
    for observer in ("Ada", "Bea"):
        book = optical["books"][observer]
        assert len(clock(book)["read"]) == 8
        first = decode(book)
        assert len(first) == 8
        gap = tuple(p - n for p, n in zip(first[:4], first[4:], strict=True))
        p, n = slopes(first)
        gain = (p[0] - n[1], p[1] - n[0])
        work = work_map(energy["books"][observer], [0, 8, -8, 16, -16, 24, -24])
        x = (work[16][0] / (2 * work[8][1]) - 1, work[16][1] / (2 * work[8][0]) - 1)
        assert 0 < x[0] < x[1] < 1
        readings.append((gap, gain, (1 - x[1] ** 2, 1 - x[0] ** 2)))
    assert readings[0] == readings[1]
    return readings[0]


def check_density_identity():
    # For G = <a,b> = i*y, the upper off-diagonal of the radial density
    # is conj(G). Multiplication of b by exp(±i theta) gives the following
    # two entries. The calibration projector difference has entry one there,
    # entry one in the conjugate position, and zero on the diagonal.
    for x, s in ((F(3, 5), F(4, 5)), (F(0), F(1)), (F(-5, 13), F(12, 13))):
        assert x * x + s * s == 1
        for y in (F(-1, 2), F(0), F(2, 7), F(1, 2)):
            plus, minus = (-s * y, -x * y), (s * y, -x * y)
            assert (plus[0] - minus[0], plus[1] - minus[1]) == (-2 * s * y, 0)
    # Single-pair control saturating h_AB=1; the imaginary Gram entries
    # from v_A=(1,0), v_B=(i,0), v_C=(0,1) have the required norm.
    vectors = ((1, 0), (1j, 0), (0, 1))
    h = []
    for a, b in ((1, 2), (2, 0), (0, 1)):
        z = sum(u.conjugate() * v for u, v in zip(vectors[a], vectors[b], strict=True))
        assert z.real == 0
        h.append(z.imag)
    assert sum(y * y for y in h) == 1


def main():
    q = aperture_rate()
    gaps, gain, sine_sq = calibrations()
    assert gaps == (19661, 39321, 58983, 78643)
    assert F(297995, 10**6) < gain[0] < gain[1] < F(302023, 10**6)
    assert F(47881, 100000) ** 2 < sine_sq[0] < sine_sq[1] < F(48011, 100000) ** 2
    check_density_identity()
    # A diagonal change of phase on the second bin leaves populations fixed.
    # The calibration projectors have kinetic energies differing by 2J.
    step = F(1, 16)
    hopping = -1 / (2 * step**2)
    assert 2 * hopping == -256
    # Use the distinct sources of uncertainty in the two raw readings.
    # The work calibration bounds |sin theta|. The optical code on each
    # normalized exposure has a half-code quantization plus a numerical bound.
    one_code_error = F(1, 2) + GAIN * NUMERICAL
    least_multiplier_sq = sine_sq[0] / 3
    floors = (5350, 10800, 16200, 21600)
    for gap, threshold in zip(gaps, floors, strict=True):
        assert (gap - 2 * one_code_error) ** 2 * least_multiplier_sq > (
            threshold + 2 * one_code_error
        ) ** 2
    throughput = 2 * q
    assert (throughput * gain[0]) ** 2 * least_multiplier_sq > F(1372, 100000) ** 2
    assert (throughput * 2 * hopping) ** 2 * least_multiplier_sq > F(1179, 100) ** 2
    print(
        "96 native aperture readings. Two observers agree on the four calibration gaps:",
        gaps,
    )
    print(
        "Certified |sin theta|: 0.47881 to 0.48011. Optical slope gain: 0.297995 to 0.302023."
    )
    print(
        "Held unsigned gap in normalized code units exceeds",
        floors,
        "at the four dwells.",
    )
    print(
        "Unconditional lower bounds: 0.01372 in optical slope and 11.79 in chamber work."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
