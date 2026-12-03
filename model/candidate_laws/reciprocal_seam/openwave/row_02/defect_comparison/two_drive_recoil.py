"""Infer two persistent rest energies from two separately stopped closed-pair releases."""
import argparse
from dataclasses import dataclass
from fractions import Fraction as Q
from itertools import product
import json
from math import isqrt
from pathlib import Path

OUTPUT = Path(__file__).with_name("two-drive-recoil.json")


@dataclass(frozen=True)
class Interval:
    low: Q
    high: Q

    def __post_init__(self):
        if self.low > self.high:
            raise ValueError("Reversed interval")

    def __add__(self, other):
        return Interval(self.low + other.low, self.high + other.high)

    def __sub__(self, other):
        return Interval(self.low - other.high, self.high - other.low)

    def __mul__(self, other):
        corners = [a*b for a, b in product((self.low, self.high), (other.low, other.high))]
        return Interval(min(corners), max(corners))

    def __truediv__(self, other):
        if other.contains(0):
            raise ValueError("Singular interval denominator")
        return self * Interval(1/other.high, 1/other.low)

    def contains(self, value):
        return self.low <= value <= self.high

    def as_record(self):
        return [str(self.low), str(self.high)]


def around(value, error):
    if error < 0:
        raise ValueError("Negative absolute error")
    return Interval(value-error, value+error)


def algebra(a, b, c, d, r, s):
    # (a,b) and (c,d) are separately stopped kinetic energies. r and s
    # bound (cp_minus)^2 − (cp_plus)^2 on the respective closed releases.
    det = b*c-a*d
    y1 = b*b - a*a + r
    y2 = d*d - c*c + s
    return det, b*y2-d*y1, a*y2-c*y1


def exact(reads, r=Q(0), s=Q(0)):
    det, n_minus, n_plus = algebra(*reads, r, s)
    if min(reads) <= 0:
        raise ValueError("Two positive kinetic pairs are required")
    if det == 0:
        return ("singular_consistent" if n_minus == n_plus == 0 else "inconsistent"), None
    energies = n_minus/(2*det), n_plus/(2*det)
    return ("identified" if min(energies) >= 0 else "outside_nonnegative_mass_shell"), energies


def bounds(reads, kinetic_error, squared_momentum_error):
    energies = [around(k, kinetic_error) for k in reads]
    if min(v.low for v in energies) <= 0:
        raise ValueError("A stopping-work interval includes zero")
    residual = around(Q(0), squared_momentum_error)
    det, n_minus, n_plus = algebra(*energies, residual, residual)
    if det.contains(0):
        return det, None
    denominator = det+det
    return det, (n_minus/denominator, n_plus/denominator)


def reference_release(e_minus, e_plus, kinetic_sum):
    # Generate the numerical control. Neither the drive label nor the
    # sum of the rest energies enters the inversion.
    a = kinetic_sum*(2*e_plus+kinetic_sum)/(2*(e_minus+e_plus+kinetic_sum))
    b = kinetic_sum-a
    assert a*a+2*a*e_minus == b*b+2*b*e_plus
    return a, b


def held_plus(e_minus, e_plus, a):
    square = e_plus*e_plus + a*a + 2*a*e_minus
    root = Q(isqrt(square.numerator), isqrt(square.denominator))
    if root*root != square:
        raise ValueError("The control's held square root must be rational")
    return root - e_plus


def held_residual(rest_intervals, held_reads, kinetic_error):
    e_minus, e_plus = rest_intervals
    a, b = [around(v, kinetic_error) for v in held_reads]
    return (e_minus+e_minus)*a+a*a-(e_plus+e_plus)*b-b*b


def run():
    truths = Q(1,2), Q(3,2)
    first, second, third = [reference_release(*truths, Q(k)) for k in (1, 2, 3)]
    assert first == (Q(2,3), Q(1,3)) and second == (Q(5,4), Q(3,4))
    reads = (*first, *second)
    status, recovered = exact(reads)
    assert status == "identified" and recovered == truths
    e, momentum_bound = Q(1,10000), Q(1,10000)
    determinant, intervals = bounds(reads, e, momentum_bound)
    assert intervals is not None and all(box.contains(v) for box,v in zip(intervals,truths,strict=True))
    # All corners are useful controls. The interval operations enclose the
    # entire input box, including interiors and repeated variables.
    for signs in product((-1, 1), repeat=6):
        shifted = [x+i*e for x,i in zip(reads,signs[:4],strict=True)]
        _, pair = exact(shifted, signs[4]*momentum_bound, signs[5]*momentum_bound)
        assert pair and all(box.contains(v) for box,v in zip(intervals,pair,strict=True))
    held = held_plus(*recovered, third[0])
    assert held == third[1] == Q(6,5)
    residual = held_residual(intervals, third, e)
    sham = third[0], Q(11,10)
    sham_residual = held_residual(intervals, sham, e)
    assert residual.contains(0) and sham_residual.low > momentum_bound
    equal_reads = (Q(1,2), Q(1,2), Q(1), Q(1))
    assert exact(equal_reads) == ("singular_consistent",None)
    for mass in (Q(1,2), Q(3,2)):
        for a,b in (equal_reads[:2],equal_reads[2:]):
            assert 2*a*mass+a*a == 2*b*mass+b*b
    assert exact((Q(1),Q(2),Q(2),Q(4))) == ("inconsistent",None)
    near_equal = Q(1), Q(1001,1000)
    near = (*reference_release(*near_equal, Q(1)), *reference_release(*near_equal, Q(2)))
    assert exact(near) == ("identified",near_equal)
    near_det, near_bounds = bounds(near,e,momentum_bound)
    assert near_bounds is None
    return {
        "units": "One reference gap for kinetic and rest energies. Squared cp differences use gap squared.",
        "domain": "Two separately stopped recoiling carriers with the same two rest energies on all releases. "
                  "A closed two-body release at rest ensures equal momentum magnitudes on each shot. "
                  "Any invisible, radiative, actuator, or background momentum contribution must be independently "
                  "excluded or bounded. Each stopping reading is a calibrated kinetic-energy difference. "
                  "Absolute momentum and a vacuum production threshold do not enter the inversion.",
        "training_kinetic_pairs": [[str(x) for x in pair] for pair in (first,second)],
        "difference_of_products_by_two_drives": str(first[1]*second[0]-first[0]*second[1]),
        "reference_rest_energies": list(map(str,truths)),
        "inferred_rest_energies": list(map(str,recovered)),
        "simultaneous_absolute_stop_error": str(e), "per_shot_squared_cp_mismatch_bound":str(momentum_bound),
        "difference_of_products_interval": determinant.as_record(),
        "certified_rest_energy_intervals": [box.as_record() for box in intervals],
        "finite_interval_proof": "Independent endpoint arithmetic on closed rational intervals encloses every "
                                 "admissible value of each expression; division is used only when the entire "
                                 "determinant interval excludes zero. Training requires a controlled rank-two "
                                 "response. The 64 error-box corners are also replayed.",
        "third_release": {"measured_minus_stopping_work": str(third[0]), "predicted_plus_stopping_work": str(held),
                          "held_plus_stopping_work": str(third[1]),
                          "held_squared_cp_difference_interval": residual.as_record(),
                          "sham_plus_work": str(sham[1]), "sham_squared_cp_difference_interval": sham_residual.as_record(),
                          "sham_exceeds_allowed_momentum_mismatch": True},
        "singular_controls": {"equal_mass_reads":list(map(str,equal_reads)),
                              "compatible_equal_mass_values": ["1/2","3/2"], "incompatible_proportional_rows": ["1","2","2","4"],
                              "near_equal_reference":list(map(str,near_equal)), "near_equal_reads":list(map(str,near)),
                              "near_equal_determinant_interval":near_det.as_record(), "near_equal_certified_energies":None},
        "Reciprocal_Seam_v3_native_rest_energies": None,
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--verify", action="store_true")
    record = json.dumps(run(),indent=2,allow_nan=False)+"\n"
    if p.parse_args().verify:
        if record != OUTPUT.read_text():
            raise SystemExit("Two-drive recoil control differs")
        print("Verified both stopping-work inversions, error bounds, singular cases and held drive.")
    else:
        OUTPUT.write_text(record)
