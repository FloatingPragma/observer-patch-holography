"""Two weak charges on the homogeneous periodic exchange circuit."""

import argparse
from functools import lru_cache
from itertools import combinations
import json
import math
from operator import index
from pathlib import Path

import numpy as np

from ...receipts import matches


HERE = Path(__file__).resolve().parent
LENGTHS = (18, 24, 30)


def pair_basis(length):
    """Unordered occupied ports, in lexicographic order; single occupancy elsewhere."""
    length = index(length)
    if length < 6 or length % 2:
        raise ValueError("The reduced basis requires an even ring of at least six ports")
    return tuple(combinations(range(length), 2))


def relative_matrix(length, mode):
    """Exchange generator in normalized separation orbits of total momentum K."""
    pair_basis(length)
    mode = index(mode) % length
    half = length // 2
    size = half - mode % 2
    cosine = 0. if mode == half else math.cos(math.pi * mode / length)
    matrix = 2*np.eye(size)
    matrix[0, 0] = 1
    for i in range(size - 1):
        scale = math.sqrt(2) if i + 2 == half else 1.
        matrix[i, i+1] = matrix[i+1, i] = -scale*cosine
    return matrix


@lru_cache(maxsize=96)
def _lowest(length, m):
    eigenvalues, vectors = np.linalg.eigh(relative_matrix(length, m))
    radial = vectors[:, 0].copy()
    if radial[0] < 0:
        radial *= -1
    # Equal separation shares one amplitude around the ring. At the antipode
    # there are only L/2 distinct configurations; odd m omits that orbit.
    basis = pair_basis(length)
    at = {pair: j for j, pair in enumerate(basis)}
    ket = np.zeros(len(basis), dtype=complex)
    k = 2*math.pi*m/length
    for d, coefficient in enumerate(radial, 1):
        count = length//2 if 2*d == length else length
        for x in range(count):
            pair = tuple(sorted((x, (x+d) % length)))
            ket[at[pair]] = coefficient * np.exp(1j*k*(x+(d-1)/2)) / math.sqrt(count)
    ket.setflags(write=False)
    return float(eigenvalues[0]), float(eigenvalues[1]), ket


def lowest_pair_state(length, mode):
    """Return (energy, normalized complex ket) in pair_basis; forward amplitudes gain exp(+iK)."""
    pair_basis(length)
    e, _, ket = _lowest(length, index(mode) % length)
    # Callers may prepare packets in place without touching the cached mode.
    return e, ket.copy()


@lru_cache(maxsize=8)
def _forward_hops(length):
    basis = pair_basis(length)
    indices = {b: i for i, b in enumerate(basis)}
    origin, destination = [], []
    for i, pair in enumerate(basis):
        for x, other in (pair, pair[::-1]):
            y = (x + 1) % length
            if y != other:
                origin.append(i)
                destination.append(indices[tuple(sorted((y, other)))])
    return np.array(origin), np.array(destination)


def center_velocity(length, ket):
    """Half the sum of forward-oriented currents of the two tagged stocks."""
    origin, destination = _forward_hops(length)
    return float(np.vdot(ket[origin], ket[destination]).imag / 2)


def mode_record(length, mode):
    """Unrounded finite quantities for the lowest two-charge state at this momentum."""
    m = index(mode) % length
    energy, next_energy, ket = _lowest(length, m)
    d = np.array([min(y-x, length-y+x) for x,y in pair_basis(length)])
    law = np.bincount(d, weights=abs(ket)**2, minlength=length//2+1)[1:]
    q = 0. if 2*m == length else abs(math.cos(math.pi*m/length))
    edge = 2 - 2*q
    # The independent copies can share an orbital. At odd total mode the
    # equal partition lies halfway between two allowed single-stock momenta.
    independent = 2 - 2*q*(math.cos(math.pi/length) if m % 2 else 1.)
    decaying = q < (1 - 2/length if m % 2 else 1.)
    # Translation eigenstates give the same reading on each of L forward seams.
    # The current meter has plus, minus and no-current outcomes.
    origin, destination = _forward_hops(length)
    a, b = ket[origin], ket[destination]
    split = float(np.sum(abs(a)**2 + abs(b)**2)) / length
    current = float(np.vdot(a, b).imag) / length
    singlet = float(np.sum(abs(a-b)**2)) / (2*length)
    if abs(length*singlet - energy) > 1e-11:
        raise ValueError("Sum of local antisymmetric readings differs from the mode energy")
    return {"mode": m, "energy": energy, "next_same_mode_gap": next_energy-energy,
            "independent_pair_floor": independent, "independent_pair_gap": independent-energy,
            "relative_band_edge": edge, "below_relative_band": decaying,
            "adjacent_probability": float(law[0]), "mean_short_separation": float(np.dot(np.arange(1, len(law)+1), law)),
            "separation_probabilities": list(map(float, law)), "one_seam_antisymmetric": singlet,
            "one_seam_current_minus_zero_plus": [split/2-current, 1-split, split/2+current],
            "center_velocity": center_velocity(length, ket)}


def compact(value):
    if isinstance(value, list):
        return [compact(x) for x in value]
    return round(value, 10) + 0. if type(value) is float else value


def survey():
    result = {}
    for length in LENGTHS:
        half = length//2
        rows = [mode_record(length, m) for m in range(half+1)]
        for row in rows:
            if row["below_relative_band"] != (row["relative_band_edge"] - row["energy"] > 1e-12):
                raise ValueError("Separation recurrence and measured band classification differ")
        h = 2*math.pi/length
        e0 = rows[-1]["energy"]
        before, after = rows[-2], mode_record(length, half+1)
        curvature = (after["energy"] + before["energy"] - 2*e0)/h**2
        velocity_response = (after["center_velocity"] - before["center_velocity"])/(2*h)
        result[str(length)] = {
            "nonnegative_modes": [{k: compact(v) for k,v in row.items()} for row in rows],
            "pi_curvature": compact(curvature), "pi_inverse_curvature": compact(1/curvature),
            "pi_signed_current_response": compact(velocity_response),
            "pi_increment_over_center_velocity_change": compact(1/velocity_response),
        }
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = survey()
    if args.verify:
        if not matches(HERE / "spectrum.json", result):
            raise SystemExit("Two-charge spectrum receipt differs")
        print("Verified the separated pair spectra at 18, 24 and 30 ports")
    else:
        print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
