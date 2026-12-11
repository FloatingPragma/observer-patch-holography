"""Weigh the dominant stationary line against parking the same negative stock.

Both arms carry the heralded lower. The always-on target bonds compare
occupation with vacancy. The receiving seam has its own measured field work.
"""

import argparse
from fractions import Fraction as F
import json
from math import asin, atan2, ceil, cos, floor, isqrt, log, pi, sin, sqrt
from pathlib import Path

import numpy as np
from mpmath.ctx_iv import MPIntervalContext
from scipy.linalg import eigh_tridiagonal

from ..charged_recoil_grating import closed_rims as rims
from ..stationary_recoil_lines.measure import potential


HERE = Path(__file__).resolve().parent
FRAME = 10**14
PHASE = 10**12
PORT = 10**7
LAST = 1024
DWELLS = tuple(F(2**j, 16) for j in range(15))
BOX = 0.005   # maximum per-quadrature error, including numeric/detector resolution
ANGLE = 0.87  # conservative angular error relative to the dominant spectral line


def norm_upper(nums, denominator):
    """Round the Euclidean norm outward in integer arithmetic."""
    square = sum(int(a)**2 for a in nums)
    root = isqrt(square)
    return F(root + (root*root < square), denominator)


def booking():
    data = json.loads((HERE / "native.json").read_bytes())
    port = data["connector"]
    a, b = port["owners"]
    assert (a, b) == (rims.TARGET[0], rims.REFERENCE[0])
    assert data["manifest_sha256"] == rims.MANIFEST
    fields = [list(map(F, port[name]["field"])) for name in ("home", "reserve")]
    sites = data["sites"]
    assert [(port[name]["stocks"][sites.index(a)], port[name]["stocks"][sites.index(b)])
            for name in ("home", "reserve")] == [(5, 0), (0, 5)]
    index = data["edges"].index(sorted((a, b)))
    assert all(v == w for j, (v, w) in enumerate(zip(*fields, strict=True)) if j != index)
    assert [v[index] for v in fields] == [-3, 0]  # canonical orientation, a < b
    for arm in ("home", "reserve"):
        assert list(map(F, port[f"{arm}_rim_outward_thirds"])) == [0]*10
    offset = sum(u*u-v*v for u, v in zip(*fields, strict=True))/18
    assert offset == F(1, 2)
    return {k: data[k] for k in ("release", "run", "manifest_sha256", "closed_enrollment_sha256",
                                  "collider_commit", "wasm_sha256", "dressing_sha256")}, offset


def excited_floor(field_gain):
    """Compare upper and lower cut-bond brackets in the full winding basis."""
    size, floor_energy = 25, F(-1, 2)
    assert field_gain*potential(size+1) - F(3, 2) > floor_energy
    for boundary in (F(0), F(1, 2)):
        previous, current, changes = F(0), F(1), 0
        for n in range(-size, size+1):
            diag = field_gain*potential(n) - (boundary if abs(n) == size else 0)
            following = (diag-floor_energy)*current - previous/4
            assert following != 0
            changes += (current > 0) != (following > 0)
            previous, current = current, following
        assert changes == 1
    return floor_energy


def spectral_frame(field_gain=F(1), spread=False):
    """Rational witnesses for propagating the sharp launch on the infinite cover.

    The omitted part of the launch vector and the defects of the first sixteen
    even Ritz columns bound the evolution at every recorded dwell by Duhamel.
    No hard wall is imposed on the physical charged motion.
    """
    if field_gain not in (F(1), F(1, 2)):
        raise ValueError("This certificate covers the two calibrated electric gains")
    size, keep = 36, 16
    positive = np.array([float(field_gain*potential(n)) for n in range(size+1)])
    off = np.full(size, -0.5)
    off[0] = -1/sqrt(2)
    eig, even = eigh_tridiagonal(positive, off)
    half = even[:, :keep].copy()
    half[1:] /= sqrt(2)
    columns = np.rint(np.vstack((half[:0:-1], half))*FRAME).astype(np.int64).astype(object)
    energies = np.rint(eig[:keep]*FRAME).astype(np.int64).astype(object)
    # The second launcher uses real amplitudes (4,7,4)/9 across three
    # adjacent windings. Its output pulses are reversed before the port read.
    profile, den = ((4, 7, 4), 9) if spread else ((0, 1, 0), 1)
    alpha = sum(c*columns[size+j] for j, c in zip((-1, 0, 1), profile, strict=True))
    start = np.zeros(2*size+1, dtype=object)
    start[size-1:size+2] = [c*FRAME**2 for c in profile]
    initial_error = norm_upper(start-columns@alpha, den*FRAME**2)
    slopes = []
    diagonal = [int(4*field_gain*potential(n)) for n in range(-size, size+1)]
    for j, e in enumerate(energies):
        v = columns[:, j]
        # Include the two first omitted sites reached by hopping beyond the cut.
        images = np.array(diagonal, dtype=object)*v
        images[1:] -= 2*v[:-1]
        images[:-1] -= 2*v[1:]
        residual = [*list(FRAME*images-4*e*v), -2*FRAME*v[0], -2*FRAME*v[-1]]
        slopes.append(norm_upper(residual, 4*FRAME**2))
    propagation_error = initial_error + LAST*sum(F(abs(a), den*FRAME)*r for a, r in zip(alpha, slopes))
    assert propagation_error < F(1, 10**8)
    # Rounding both phase quadratures to the PHASE grid adds at most
    # sqrt(2)/PHASE times the sum of the weighted column norms.
    phase_error = 2*sum(F(abs(a), den*FRAME)*norm_upper(v, FRAME)
                        for a, v in zip(alpha, columns.T, strict=True))/PHASE
    assert propagation_error + phase_error < F(2, 10**8)
    # Separate the genuine ground projection by counting both reflection sectors.
    gap = excited_floor(field_gain) - F(energies[0], FRAME)
    vnorm = norm_upper(columns[:, 0], FRAME)
    vnorm_lower = vnorm-F(1, FRAME)
    lower = (F(abs(alpha[0]), den*FRAME) - slopes[0]/gap)/vnorm
    assert gap > F(1, 20) and lower**2 > F(58, 100)
    assert slopes[0]/vnorm_lower < F(1, 10**10)
    ground = F(energies[0], FRAME)
    bracket = [floor((ground-F(1, 10**10))*10**8), ceil((ground+F(1, 10**10))*10**8)]
    return energies, columns, alpha, size, profile, den, bracket


def phase_code(e, time, charge_offset, interval):
    angle = -time*(F(e, FRAME)+charge_offset)
    radians = interval.mpf(angle.numerator)/angle.denominator
    def rounded(x):
        n = round(float(x.mid)*PHASE)
        assert interval.mpf(n-1)/PHASE < x < interval.mpf(n+1)/PHASE
        return n
    return rounded(interval.cos(radians)), rounded(interval.sin(radians))


def port_reading(frame, time, load_gain, connector, interval):
    energies, columns, alpha, size, profile, den, _ = frame
    shift = 2*load_gain+1+connector  # two unequal-load contacts, two half-odd projectors
    angles = np.array([phase_code(e, time, shift, interval) for e in energies], dtype=object)
    target = columns @ (alpha[:, None]*angles)
    unit = den**2*FRAME**2*PHASE
    # Matched inverse pulses act on all translates of the same three sites.
    # Pad the clipped frame with zeros to include the full home projector.
    after = np.pad(target, ((1, 1), (0, 0)))
    home_rows = sum(c*after[j:j+len(target)] for j, c in enumerate(profile))
    real, imag = (F(int(c), unit) for c in home_rows[size])
    # Other winding words can also put the charged stock at home. They enter
    # the detection probability, but their field words cannot interfere with park.
    home = sum(F(int(re)**2 + int(im)**2, unit**2)
               for n, (re, im) in enumerate(home_rows, -size) if n % 10 == 0)
    eligible = (1 + home)/2
    def outcomes(mean):
        # All denominators are PORT. Balance the last bin so every trial counts.
        plus, minus = [round(PORT*(eligible+s*mean)/2) for s in (1, -1)]
        return [plus, minus, PORT-plus-minus]
    return dict(dwell=str(time), x=outcomes(real), y=outcomes(imag))


def pointer(row, axis):
    plus, minus, outside = row[axis]
    if min(plus, minus, outside) < 0 or plus+minus+outside != PORT:
        raise ValueError("Invalid all-outcome connector reading")
    return (plus-minus)/PORT


def infer_line(rows, box=BOX):
    """Alias-safe inference from the two connector signs, with no line frequency input."""
    assert asin(.42/.58) + asin(sqrt(2)*box/.16) < ANGLE and 3*ANGLE < pi
    low, high = 0., 36.  # loose band from positivity and the home trial work
    for row in rows:
        t = float(F(row["dwell"]))
        x, y = pointer(row, "x"), pointer(row, "y")
        if (x*x+y*y)**.5 + sqrt(2)*box < .16:
            raise ValueError("Port fringe is too small for the certified launch overlap")
        theta = -atan2(y, x)
        first = ceil((t*low-ANGLE-theta)/(2*pi))
        last = floor((t*high+ANGLE-theta)/(2*pi))
        if first != last:
            raise ValueError("Clock and phase records do not identify one compatible turn")
        centre = theta+2*pi*first
        low, high = max(low, (centre-ANGLE)/t), min(high, (centre+ANGLE)/t)
    return low, high


def endpoints(low, high):
    return [floor(low*10**7)/10**7, ceil(high*10**7)/10**7]


def field_only_interval(records, clock):
    """Reconstruct the connector work from both signs on sharp held stock."""
    low, high = 0., 1.  # the two specified electric gain settings lie in this band
    for row in records:
        x, y = (2*row[key]/PORT-1 for key in ("x_plus", "y_plus"))
        radius = sqrt(2)*BOX
        length = (x*x+y*y)**.5
        if length <= radius or abs(1-length) > radius:
            raise ValueError("Field-only quadratures disagree with a pure sharp-field fringe")
        # Both registered dwells put the entire prior below a half turn.
        theta, angle = -atan2(y, x), asin(radius/length)
        t = row["dwell"]
        low, high = max(low, (theta-angle)/t), min(high, (theta+angle)/t)
    if low > high:
        raise ValueError("No constant connector field work fits the two exposures")
    return endpoints(low/clock[1], high/clock[0])


def wide_packet(half_width):
    """Local bond and field means for a flat packet on consecutive decoded windings."""
    width = 2*half_width+1
    kinetic = F(1, width)  # two end contacts, each odd with probability 1/(2 width)
    electric = sum(potential(n) for n in range(-half_width, half_width+1))/width
    return kinetic, electric


def run():
    source, connector = booking()
    original = spectral_frame()
    c4 = spectral_frame(F(1, 2), spread=True)
    iv = MPIntervalContext()
    iv.dps = 35
    # Sixteen elementary bookings drive a neutral dimer on its first rising
    # branch. Its bin probability has 1e-4 total allowed readout error.
    dimer = round(PORT*sin(0.5)**2)
    probability = dimer/PORT
    clock = [2*asin(sqrt(probability+s*1e-4)) for s in (-1, 1)]
    # Hold the tag motion and expose just the electric field. Both connector
    # arms return to eligibility. Read the work before unblinding the ring.
    reference, field_intervals = {}, {}
    for label, e in (("row02", connector), ("c4", connector/2)):
        records = []
        for t in (1, 2):
            x, y = phase_code(0, F(t), e, iv)
            records.append(dict(dwell=t, x_plus=round(F(PHASE+x, 2*PHASE)*PORT),
                                y_plus=round(F(PHASE+y, 2*PHASE)*PORT)))
        reference[label] = records
        field_intervals[label] = field_only_interval(records, clock)
    panels = {}
    for label, gain, field_gain, frame in (("8", 8, F(1), original), ("4", 4, F(1), original),
                                           ("c4", 8, F(1, 2), c4), ("c4_no_load_cost", 0, F(1, 2), c4)):
        electric = connector*field_gain
        rows = [port_reading(frame, t, gain, electric, iv) for t in DWELLS]
        lo, hi = infer_line(rows)
        raw = endpoints(lo/clock[1], hi/clock[0])
        field_lo, field_hi = field_intervals["c4" if field_gain == F(1, 2) else "row02"]
        target = endpoints(raw[0]-field_hi, raw[1]-field_lo)
        # At a fresh non-dyadic dwell, predict a bounded Ramsey sign using
        # at least .58 ground weight and allowing arbitrary other spectral phases.
        held_t = F(2, 5)
        centre, radius = (lo+hi)*float(held_t)/2, (hi-lo)*float(held_t)/2
        bounds = [endpoints(max(-1, .58*(fn(centre)-radius)-.42),
                            min(1, .58*(fn(centre)+radius)+.42))
                  for fn in (cos, lambda z: -sin(z))]
        held = port_reading(frame, held_t, gain, electric, iv)
        for axis, (lower, upper) in zip(("x", "y"), bounds, strict=True):
            assert lower-BOX <= pointer(held, axis) <= upper+BOX
        baseline = (2*gain+1)*10**8
        bracket = [int(e+baseline) for e in frame[-1]]
        assert target[0] <= bracket[0]/10**8 <= bracket[1]/10**8 <= target[1]
        panels[label] = dict(local_hands=rows, observed_phase_rate=endpoints(lo, hi),
                             load_contrast=gain, field_work_relative_to_row02=str(field_gain),
                             split_pulse_amplitudes=[str(F(c,frame[5])) for c in frame[4]],
                             connector_work=str(electric), raw_clock_calibrated_gap=raw,
                             target_minus_empty=target, certified_target_in_1e_minus_8=bracket,
                             held_sign_forecasts=bounds, held=held)
    assert panels["8"]["held_sign_forecasts"][0][0] > BOX
    assert panels["4"]["held_sign_forecasts"][0][1] < -BOX
    release_control = []
    for L in (4, 16, 64):
        kinetic, electric = wide_packet(L)
        eta = F(1, (2*L+1)**3)
        assert 0 < kinetic + eta*electric < F(2, 2*L+1)
        release_control.append(dict(half_width=L, field_gain=str(eta),
                                    odd_work=str(kinetic), field_work=str(eta*electric),
                                    ground_residual_upper=str(kinetic+eta*electric)))
    return dict(source=source, launch_owner=rims.TARGET[0], reserve_owner=rims.REFERENCE[0],
                denominator=PORT, outcomes=["plus", "minus", "outside"],
                data="Rounded simulated outcome probabilities; independent-copy requirements below.",
                connector_home_minus_reserve=str(connector), clock_transfer_numerator=dimer,
                time_per_sixteen_bookings=endpoints(*clock), sharp_field_calibration=reference,
                field_only_clock_calibrated_intervals=field_intervals,
                processed=panels, weakening_field_controls=release_control,
                ground_weight_lower="29/50", magnitude_floor="4/25",
                per_quadrature_total_error=BOX, clock_probability_total_error=1e-4,
                # Union budget .005 to one clock, .005 to 136 signed means
                # (4 panels x 16 dwells x 2 signs, plus 8 field calibration signs).
                # Signed variables range over [-1,1]; clock variables over [0,1].
                per_setting_copies_99pct=ceil(2*log(2*136/.005)/(.00499**2)),
                clock_copies_99pct=ceil(log(2/.005)/(2*(.0000999**2))))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--verify", action="store_true")
    group.add_argument("--write", action="store_true")
    args = parser.parse_args()
    path = HERE / "parking.json"
    data = run()
    if args.write:
        path.write_text(json.dumps(data, indent=2)+"\n", encoding="utf-8", newline="\n")
    elif data != json.loads(path.read_bytes()):
        raise SystemExit("Connector phase or calibrated stationary line differs from receipt.")
    else:
        print("Verified both stationary insertion energies, full connector pointers and remote clock calibration.")
