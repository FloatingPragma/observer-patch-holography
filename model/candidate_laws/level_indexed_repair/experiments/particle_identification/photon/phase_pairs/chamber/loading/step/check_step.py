"""Score the issued words and test the signed work and current on cut 32."""

from fractions import Fraction as F
import gzip
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[5] / "energy_closure"))
from check import G, M, T, TAU, clock, decode  # noqa: E402

# The response of this two-dwell meter on energy E is f(ET)/T.
# f'(x)-1 = -(2/3)(1-cos(x/2))**2, so |f(x)-x| <= |x|**5/480.
ROUNDING = F(3, 2 * G)
ALLOWANCE = F(1, 10**6)
WORK_ERROR = 2 * (M**5 * T**4 / 480 + ROUNDING / T + ALLOWANCE)
# The fifth derivative of the odd population is bounded using the first
# commutator (norm 128) and four more commutators (factor <= 2M each).
CURRENT_ERROR = 128 * (2 * M * TAU) ** 4 / 288 + ROUNDING / TAU + ALLOWANCE
CASES = {
    # Sign and squared magnitude of imaginary target coherence; sign of its real part.
    "imag-plus": (1, F(1, 4), 0),
    "imag-minus": (-1, F(1, 4), 0),
    "real-plus": (0, 0, 1),
    "real-minus": (0, 0, -1),
    "left-spill": (0, 0, 0),
    "right-spill": (0, 0, 0),
    "below": (1, F(9 * 91, 100**2), 0),
    "threshold": (1, F(1, 12), 0),
    "above": (1, F(9, 100), 0),
    "cancel-uniform": (1, F(1, 8), 0),
}


def read_archive(path):
    with gzip.open(path) as stream:
        return json.load(stream)


def read_words(row, paid, credits, size):
    assert (row["level"], row["paid"]) == (202, paid)
    pair = []
    for (who, home), end in zip((("Ada", 0), ("Bea", 5)), credits, strict=True):
        book = row["books"][who]
        assert (book["home"], clock(book)["read"][-1]) == (home, end)
        pair.append(decode(book))
    assert len(pair[0]) == size and pair[0] == pair[1]
    return pair[0]


def encloses(estimate, error, sign, square):
    if sign == 0:
        assert square == 0 and abs(estimate) <= error
    else:
        signed = sign * estimate
        assert (
            signed > error and (signed - error) ** 2 <= square <= (signed + error) ** 2
        )


def check_mask():
    # Integer exponents of i avoid floating-point complex phases. Only bond 31
    # changes. Its two rival signs give factors i and -i, or 1 and -1.
    for phase in (1, 3, 0, 2):
        mask = [0] * 32 + [phase] * (4095 - 32)
        factors = [(b - a) % 4 for a, b in zip(mask, mask[1:])]
        assert factors[31] == phase
        assert all(v == 0 for i, v in enumerate(factors) if i != 31)
    # The signs are independently fixed by the two Hermitian hopping terms.
    for z in (0.5, -0.5, 0.5j, -0.5j, 0.25 + 0.125j):

        def bond(phase):
            return -256 * (phase * z).real

        assert bond(1j) - bond(-1j) == 512 * z.imag
        assert bond(1) - bond(-1) == -512 * z.real


def main():
    check_mask()
    work = read_archive(HERE / "books.json.gz")
    current = read_archive(HERE / "current.json.gz")
    old = read_archive(HERE.parent / "books.json.gz")
    assert set(work) == set(current) == set(CASES)
    assert WORK_ERROR < F(3974, 10**6) and CURRENT_ERROR < F(3041, 10**6)
    bound_sq = F(512**2, 12)
    results = {}
    for name, (sign, square, real_sign) in CASES.items():
        words = read_words(work[name], 230854, (25405, 51546), 12)
        energies = [F(8 * words[i + 1] - words[i], 3 * G * T) for i in range(0, 12, 2)]
        step, real, uniform = (energies[i] - energies[i + 1] for i in (0, 2, 4))
        a, b, c, d = read_words(current[name], 98374, (10621, 22170), 4)
        flux = F(8 * (c - d) - (a - b), 6 * G * TAU)
        encloses(step / 512, WORK_ERROR / 512, sign, square)
        encloses(flux / 256, CURRENT_ERROR / 256, sign, square)
        assert abs(real + 256 * real_sign) <= WORK_ERROR
        assert abs(step - 2 * flux) <= WORK_ERROR + 2 * CURRENT_ERROR
        if name.endswith("spill"):
            for book in old[name]["books"].values():
                assert decode(book)[6:10] == words[8:12]
            assert words[:2] == words[2:4] and 73 < uniform < 74
        if name.startswith("real"):
            assert words[:2] == words[2:4] and uniform == 0
        if name == "cancel-uniform":
            assert uniform == 0 and step > 181
        results[name] = step, real, uniform, flux
        print(
            f"{name:15} {float(step):12.6f} {float(real):12.6f} {float(uniform):12.6f} {float(flux):12.6f}"
        )
    assert results["imag-plus"][0] == -results["imag-minus"][0]
    assert results["real-plus"][1] == -results["real-minus"][1]
    assert (results["below"][0] + WORK_ERROR) ** 2 < bound_sq
    assert (results["above"][0] - WORK_ERROR) ** 2 > bound_sq
    print(
        "Absolute errors below 0.003974 per work difference and 0.003041 per current."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
