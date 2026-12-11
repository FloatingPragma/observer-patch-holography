"""Weigh the impulse response of one stationary negative stock by its dipole spectrum."""

import argparse
from fractions import Fraction
from hashlib import sha256
import json
from math import acos, asin, ceil, cos, floor, isqrt, log, pi, sin, sqrt
from pathlib import Path

import numpy as np

from ..charged_recoil_grating import closed_rims as rims
from ..stationary_recoil_lines import measure as lines


HERE = Path(__file__).resolve().parent
SHOTS = 2**28
BEAT_TRIALS = 2**35
SEED = 26021203
CLIP = 5
ERR = 1e-8  # per bounded probability or normalized pointer expectation
LOG = log(4000)  # two-sided failure probability 0.0005 per bounded mean


def bracket(x, width, n):
    half = width * (sqrt(LOG / (2 * n)) + ERR)
    return (x - half, x + half)


def bounds(values):
    if values is None:
        return None
    lo, hi = values
    return [floor(Fraction(float(lo)) * 10**8) / 10**8, ceil(Fraction(float(hi)) * 10**8) / 10**8]


def near_score(holder, forward_delta):
    """Signed read of the lower stock and its forward seam relative to loading."""
    if holder == rims.TARGET[1] and forward_delta == 0:
        return 1
    if holder == rims.TARGET[-1] and forward_delta == -3:
        return -1
    return 0


def signed_interval(difference, trials):
    if trials == 0:
        return -1.0, 1.0
    low, high = bracket(difference / trials, 2, trials)
    return max(-1, low), min(1, high)


def product_interval(a, b):
    if a is None:
        return None
    ends = [x*y for x in a for y in b]
    return min(ends), max(ends)


def compare_held(predicted, measured):
    if predicted is None or measured is None:
        return "unresolved"
    if max(predicted[0], measured[0]) > min(predicted[1], measured[1]):
        return "disjoint"
    return "overlap"


def beat_interval(limits, clock, max_gap):
    """Invert the measured sine ratio, allowing unresolved and incompatible comparisons."""
    x, y = limits
    lo, hi = clock
    if lo > hi:
        return None
    if lo <= 0 or max_gap*hi >= pi or x[0] <= 0 <= x[1]:
        return (0, max_gap)
    ratios = [v/(2*u) for v in y for u in x]
    least, greatest = max(-1, min(ratios)), min(1, max(ratios))
    if least > greatest:
        return None
    low, high = acos(greatest)/hi, min(max_gap, acos(least)/lo)
    return (low, high) if low <= high else None


def calibrated_clock(rng, time, gain=1.0):
    count = int(rng.binomial(SHOTS, sin(gain * time / 2)**2))
    p = bracket(count / SHOTS, 1, SHOTS)
    return count, tuple(2 * asin(sqrt(max(0, min(1, x)))) for x in p)


def modes(hopping=1.0, field_gain=1.0):
    """Simulate the supplied first even and first odd filters on the covered winding."""
    from scipy.linalg import eigh_tridiagonal

    n = np.arange(-35, 36)
    v = np.array([float(lines.potential(int(i))) for i in n])
    eig, vec = eigh_tridiagonal(field_gain * v, np.full(len(n)-1, -hopping/2))
    g, odd = vec[:, 0], vec[:, 1]
    g *= np.sign(g[n == 0].item())
    odd *= np.sign(odd[n == 1].item())
    return n, eig[:2], g, odd


def sturm_count(cut, field_gain, lower, size=25):
    previous, pivot, changes = Fraction(0), Fraction(1), 0
    for i in range(-size, size+1):
        diag = field_gain * lines.potential(i)
        if lower and abs(i) == size:
            diag -= Fraction(1, 2)
        following = (diag-cut)*pivot - previous/4
        assert following
        changes += (following > 0) != (pivot > 0)
        previous, pivot = pivot, following
    return changes


def certify_modes(n, eig, g, odd, field_gain):
    """Bound eigenvector error on the infinite cover, including omitted exterior hops."""
    # The uncut operator lies between the finite Dirichlet compression (upper
    # eigenvalue bounds) and the two cut ends decreased by 1/2 (lower bounds).
    # All exterior energies exceed the largest separation cut.
    assert field_gain * lines.potential(26) - Fraction(3, 2) > 1
    # One cut between the first two eigenvalues and one before the third.
    # Both approximations lie over 0.15 from every other true energy.
    split, top = ((Fraction(-2, 5), Fraction(2, 5)) if field_gain == 1
                  else (Fraction(-1, 2), Fraction(-1, 10)))
    for cut, count in ((split, 1), (top, 2)):
        assert sturm_count(cut, field_gain, True) == sturm_count(cut, field_gain, False) == count
    assert float(split) - eig[0] > 0.15 and eig[1] - float(split) > 0.15 and float(top) - eig[1] > 0.15
    for val, vec in zip(eig, (g, odd), strict=True):
        # Exact rationals for the binary numbers actually used in the sampler.
        e = Fraction(float(val))
        v = [Fraction(float(z)) for z in vec]
        residual = [(field_gain * lines.potential(int(i)) - e) * x
                    - ((v[k-1] if k else 0) + (v[k+1] if k+1 < len(v) else 0))/2
                    for k, (i, x) in enumerate(zip(n, v, strict=True))]
        residual.extend([-v[0]/2, -v[-1]/2])
        assert sum(x*x for x in residual) < Fraction(1, 10**26)
        assert abs(sum(x*x for x in v) - 1) < Fraction(1, 10**14)
        assert sum((int(i)*x)**2 for i, x in zip(n, v, strict=True)) < 64
    # Norms differ from one by <1e-14. Up to their fixed signs the vector
    # errors are <sqrt(2)*1.01e-13/0.15+1e-14 < 1e-12.


def static_twist_and_gain_control(field_gain):
    n, _, g, _ = modes(field_gain=field_gain)
    phase = np.exp(1j * n * (pi/7))
    potential = np.array([float(field_gain*lines.potential(int(i))) for i in n])
    h = np.diag(potential) - (np.eye(len(n), k=1) + np.eye(len(n), k=-1))/2
    twisted = np.diag(potential).astype(complex)
    twisted += -np.exp(-1j*pi/7) * np.eye(len(n), k=1) / 2
    twisted += -np.exp(1j*pi/7) * np.eye(len(n), k=-1) / 2
    np.testing.assert_allclose(twisted, phase[:, None]*h*phase.conj(), rtol=0, atol=4e-14)
    v = phase*g
    assert abs(np.vdot(v, twisted@v) - np.vdot(g, h@g)) < 1e-13
    _, _, changed, _ = modes(hopping=0.5, field_gain=field_gain)
    return dict(static_twist_over_pi="1/7", stationary_energy_change=0,
                half_exchange_inverse_impulse_mass=round(float(changed[:-1]@changed[1:])/2, 9))


def three_kick_work(response, response_interval):
    """Finite convexity witness for translating one fixed mechanical momentum law."""
    ks = (2, 3, 4)
    work = [response * (1 - cos(k*pi/5)) for k in ks]
    # 2(1-cos(pi/5))*cos(3pi/5) = 1-sqrt(5)/2. Enclose that negative
    # multiplier exactly before multiplying the measured positive interval.
    scale = 10**14
    root = isqrt(5*scale**2)
    coef_lo = 1-Fraction(root+1, 2*scale)
    coef_hi = 1-Fraction(root, 2*scale)
    inferred = None
    if response_interval is not None:
        a_lo, a_hi = [Fraction(str(a)) for a in response_interval]
        inferred = [floor(coef_lo*a_hi*10**8)/10**8, ceil(coef_hi*a_lo*10**8)/10**8]
    return dict(neutral_recoil_bins=list(ks), calculated_work=[round(v, 10) for v in work],
                second_difference_per_response="1-sqrt(5)/2",
                calculated_second_difference=round(work[2]-2*work[1]+work[0], 10),
                inferred_second_difference=inferred,
                excludes_nonnegative_second_difference=(inferred[1] < 0 if inferred else None))


def source():
    enrollment = (rims.HERE / "closed-enrollment.json").read_bytes().replace(b"\r\n", b"\n")
    receipt = json.loads(enrollment)
    assert receipt["manifest_sha256"] == rims.MANIFEST
    manifest = rims.HERE.parents[2] / "runs/level202-r7904/manifest.json"
    assert sha256(manifest.read_bytes().replace(b"\r\n", b"\n")).hexdigest() == rims.MANIFEST
    assert [r[:2] for r in receipt["oriented_gates_owner_peer_slots_rank_receipts_flux"]] == [
        list(edge) for edge in rims.enrolled_edges()
    ]
    lines.check_winding_receiver(40)
    electric, _ = rims.records(-35, 100)
    assert all(v - electric[0] == lines.potential(i) for i, v in electric.items())
    return dict(release="20261203-electric-seams-v1", manifest_sha256=rims.MANIFEST,
                enrollment_sha256=sha256(enrollment).hexdigest(),
                birth=[1557806150,1557806151], ring=rims.TARGET, load_routes=rims.LOAD,
                clock=list(rims.REFERENCE[1:3]), even_odd_detectors=[rims.TARGET[1], rims.TARGET[-1]],
                beat_gates_owner_forward_peer_delta_thirds_score=[
                    [rims.TARGET[1], rims.TARGET[2], 0, 1],
                    [rims.TARGET[-1], rims.TARGET[0], -3, -1]])


def acquire(field_gain, seed, first, grating_gain=None):
    n, eig, g, odd = modes(field_gain=float(field_gain))
    certify_modes(n, eig, g, odd, field_gain)
    omega = eig[1] - eig[0]
    rng = np.random.default_rng(seed)
    # Every circuit below starts from the indicated filtered class. Independently
    # report both opening failures and ground-filter refusals at its source.
    lower = int(rng.binomial(SHOTS, 0.5))
    ground = int(rng.binomial(lower, g[n == 0].item()**2))
    clocks = []
    for t in (first, 2*first):
        clicks, clock = calibrated_clock(rng, t)
        clocks.append(dict(clicks=clicks, copies=SHOTS, exposure=bounds(clock)))
    lo = max(clocks[0]["exposure"][0], clocks[1]["exposure"][0]/2)
    hi = min(clocks[0]["exposure"][1], clocks[1]["exposure"][1]/2)
    # Use the same charged pair on a field-parked isolated single gateway.
    # An underlying common gain is bounded on its first rising calibration branch.
    clicks, angle = calibrated_clock(rng, first)
    gain = (angle[0] / hi, angle[1] / lo) if 0 < lo <= hi else None

    # Reuse the neutral recoil grating and the TWO-line filter. The near
    # station asymmetry at t and 2t removes the unknown transition visibility.
    if grating_gain is None:
        grating_gain = field_gain
    # One scan accumulates 5 * grating_gain * w(10w+9) extra electric
    # energy at winding w. Give every winding the same phase.
    grating_turns = 1/(5*grating_gain)
    assert 5*grating_gain*grating_turns == 1
    grating_time = 2*pi*float(grating_turns)
    gate = abs(np.exp(16j * grating_time) - 1)**2 / 100
    c = np.array([v @ (np.exp(2j*pi*n/10)*g) for v in (g, odd)])
    admitted = np.vdot(c, c).real
    assert 0.5 < admitted <= 1  # bounded conditioning error for the Ritz calculation
    readings = np.array([near_score(rims.TARGET[i % 10], 3*(i//10)) for i in n])
    beats = []
    limits = []
    for t in (first, 2*first):
        herald = int(rng.binomial(BEAT_TRIALS, gate))
        accepted = int(rng.binomial(herald, admitted))
        state = (g*c[0] + odd*c[1]*np.exp(-1j*omega*t))/sqrt(admitted)
        p, m = [np.sum(abs(state[readings == sign])**2) for sign in (1, -1)]
        a, b, z = rng.multinomial(accepted, [p, m, 1-p-m]).tolist()
        limits.append(signed_interval(a-b, accepted))
        beats.append([herald, accepted, a, b, z])
    # H >= -J. The antisymmetric (+1,-1) trial word has energy field_gain/2.
    # Use the independent charged-link gain interval to choose the cosine branch.
    gap_ceiling = bounds(gain)[1] + float(field_gain)/2 if gain is not None else None
    gap = beat_interval(limits, (lo, hi), gap_ceiling) if gap_ceiling is not None else None

    # Passing the odd filter AND the clipped-dipole flag is one joint outcome.
    # All failures, including a bright flag on any other line, are retained.
    dip = np.clip(n, -CLIP, CLIP) * g / CLIP
    bright = float(dip @ dip)
    odd_and_bright = float((odd @ dip)**2)
    passed, other, dark = rng.multinomial(SHOTS, [odd_and_bright, bright-odd_and_bright, 1-bright]).tolist()
    d2_lower = CLIP**2 * max(0, bracket(passed/SHOTS, 1, SHOTS)[0])
    # Real two-link quadrature, sampled at one uniformly random start address.
    c2 = float(g[2:] @ g[:-2])
    ideal_response = float(g[:-1] @ g[1:])
    assert abs(float(odd @ (n*g))) < 2
    assert 2*omega*CLIP**2*odd_and_bright <= ideal_response+ERR
    assert ideal_response <= (1-c2)/omega+ERR
    a, b, z = rng.multinomial(SHOTS, [(1+c2)/10, (1-c2)/10, 0.8]).tolist()
    c2_lo, c2_hi = bracket(5*(a-b)/SHOTS, 10, SHOTS)
    inverse_mass = mass = fraction_lower = None
    status = "clock or beat incompatible" if gap is None else "unresolved"
    if gain is not None and gap is not None and gap[0] > 0:
        lower_a = 2 * gap[0] * d2_lower
        upper_a = gain[1]**2 * (1-c2_lo) / gap[0]
        if lower_a <= upper_a and upper_a > 0:
            inverse_mass = (lower_a, upper_a)
            fraction_lower = floor((lower_a/upper_a)*1e8)/1e8
            if lower_a > 0:
                mass = (1/upper_a, 1/lower_a)
                status = "positive finite response"
        else:
            status = "work and dipole intervals incompatible"

    # Reserve both signs of neutral recoil bin 2. On each accepted copy choose
    # one of two disjoint bond matchings, and read the complete signed current.
    q = 2*pi*2/10
    mean = float(g[:-1] @ g[1:]) * sin(q)
    signed_heralds = rng.multinomial(SHOTS, [gate, gate, 1-2*gate]).tolist()
    held = []
    for sign, trials in zip((1,-1), signed_heralds[:2], strict=True):
        plus = int(rng.binomial(trials, (1 + sign*mean)/2))
        measured = signed_interval(2*plus-trials, trials)
        velocity = product_interval(gain, measured)
        aligned = velocity if velocity is None or sign == 1 else (-velocity[1], -velocity[0])
        held.append(dict(sign=sign, plus=plus, minus=trials-plus,
                         signed_velocity=bounds(velocity), signed_velocity_magnitude=bounds(aligned)))
    prediction = product_interval(inverse_mass, (sin(q), sin(q)))
    for row in held:
        measured = row["signed_velocity_magnitude"]
        row["work_prediction_comparison"] = compare_held(bounds(prediction), measured)
    return dict(
        field_energy_coefficient_in_thirds=str(field_gain/18), seed=seed,
        standard_copies=SHOTS, ground_preparation=[SHOTS,lower,ground],
        clock_calibrations=clocks, field_parked_charge_hop_calibration=dict(clicks=clicks, gain=bounds(gain)),
        grating_field_energy_coefficient_in_thirds=str(grating_gain/18),
        grating_time_in_full_turns=str(grating_turns), probability_per_nonzero_recoil_bin=round(gate, 12),
        beat_attempts_per_mark=BEAT_TRIALS, neutral_bin_one_doublet_near_plus_minus_other=beats,
        calibrated_gap_ceiling=gap_ceiling, measured_dipole_frequency=bounds(gap), clipped_coordinate_limit=CLIP,
        flag_and_odd_flag_and_other_dark=[passed,other,dark],
        measured_first_dipole_strength_lower=floor(d2_lower*1e8)/1e8,
        two_step_positive_negative_miss=[a,b,z], measured_two_step_real=bounds((c2_lo,c2_hi)),
        inferred_inverse_impulse_mass=bounds(inverse_mass), inferred_impulse_mass=bounds(mass),
        inference_status=status,
        exact_law_inverse_mass=round(float(g[:-1] @ g[1:]),10),
        exact_law_mass=round(1/float(g[:-1] @ g[1:]),10),
        measured_first_line_fraction_lower=fraction_lower,
        held_recoil_positive_negative_other=signed_heralds, held_signed_current=held,
        predicted_held_velocity_magnitude=bounds(prediction),
        shifted_stationary_ground=round(float(eig[0]), 10),
        first_odd_gap=round(float(omega), 10),
        first_odd_fraction=round(2*float(omega)*float(odd@(n*g))**2/float(g[:-1]@g[1:]),10),
        three_kick_work=three_kick_work(float(g[:-1]@g[1:]), bounds(inverse_mass)),
        controls=static_twist_and_gain_control(float(field_gain)),
    )


def run():
    return {**source(), **acquire(Fraction(1), SEED, 0.9),
            "c4_equal_exposure": acquire(Fraction(1, 2), SEED+2, 1.4),
            "c4_release_with_higher_gain_grating": acquire(Fraction(1, 2), SEED+1, 1.4, Fraction(1))}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--verify", action="store_true")
    mode.add_argument("--write", action="store_true")
    args = parser.parse_args()
    output = run()
    path = HERE / "inertia.json"
    if args.write:
        path.write_text(json.dumps(output, indent=2) + "\n", encoding="utf-8", newline="\n")
    elif output != json.loads(path.read_bytes()):
        raise SystemExit("Stationary charged dipole or held current differs.")
    else:
        print("Verified the filtered negative stock's impulse mass and both held currents.")
