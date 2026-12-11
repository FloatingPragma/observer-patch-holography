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
    lo, hi = values
    return [floor(lo * 10**8) / 10**8, ceil(hi * 10**8) / 10**8]


def calibrated_clock(rng, time, gain=1.0):
    count = int(rng.binomial(SHOTS, sin(gain * time / 2)**2))
    p = bracket(count / SHOTS, 1, SHOTS)
    return count, tuple(2 * asin(sqrt(x)) for x in p)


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
    scale = 10**14
    for val, vec in zip(eig, (g, odd), strict=True):
        e = Fraction(round(val * scale), scale)
        v = [Fraction(round(z * scale), scale) for z in vec]
        residual = [(field_gain * lines.potential(int(i)) - e) * x
                    - ((v[k-1] if k else 0) + (v[k+1] if k+1 < len(v) else 0))/2
                    for k, (i, x) in enumerate(zip(n, v, strict=True))]
        residual.extend([-v[0]/2, -v[-1]/2])
        assert sum(x*x for x in residual) < Fraction(1, 10**24)
        assert abs(sum(x*x for x in v) - 1) < Fraction(1, 10**12)
    # The residual gives <6.7e-12 orthogonal amplitude before normalization.
    # Grid rounding of the 71-vector adds <1e-13 in norm.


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
    a_lo, a_hi = [Fraction(str(a)) for a in response_interval]
    assert 0 < a_lo <= a_hi and coef_lo < coef_hi < 0
    return dict(neutral_recoil_bins=list(ks), calculated_work=[round(v, 10) for v in work],
                second_difference_per_response="1-sqrt(5)/2",
                calculated_second_difference=round(work[2]-2*work[1]+work[0], 10),
                inferred_second_difference=[floor(coef_lo*a_hi*10**8)/10**8,
                                            ceil(coef_hi*a_lo*10**8)/10**8])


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
                clock=list(rims.REFERENCE[1:3]), even_odd_detectors=[rims.TARGET[1], rims.TARGET[-1]])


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
    gain = (angle[0] / hi, angle[1] / lo)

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
    beats = []
    limits = []
    for t in (first, 2*first):
        herald = int(rng.binomial(BEAT_TRIALS, gate))
        accepted = int(rng.binomial(herald, admitted))
        state = (g*c[0] + odd*c[1]*np.exp(-1j*omega*t))/sqrt(admitted)
        p, m = [abs(state[n == i].item())**2 for i in (1, -1)]
        a, b, z = rng.multinomial(accepted, [p, m, 1-p-m]).tolist()
        limits.append(bracket((a-b)/accepted, 2, accepted))
        beats.append([herald, accepted, a, b, z])
    x, y = limits
    gap = (acos(y[1]/(2*x[0]))/hi, acos(y[0]/(2*x[1]))/lo)
    assert gap[0] > 0 and (1+float(field_gain)/2)*hi < pi

    # Passing the odd filter AND the clipped-dipole flag is one joint outcome.
    # All failures, including a bright flag on any other line, are retained.
    dip = np.clip(n, -CLIP, CLIP) * g / CLIP
    bright = float(dip @ dip)
    odd_and_bright = float((odd @ dip)**2)
    passed, other, dark = rng.multinomial(SHOTS, [odd_and_bright, bright-odd_and_bright, 1-bright]).tolist()
    d2_lower = CLIP**2 * max(0, bracket(passed/SHOTS, 1, SHOTS)[0])
    # Real two-link quadrature, sampled at one uniformly random start address.
    c2 = float(g[2:] @ g[:-2])
    a, b, z = rng.multinomial(SHOTS, [(1+c2)/10, (1-c2)/10, 0.8]).tolist()
    c2_lo, c2_hi = bracket(5*(a-b)/SHOTS, 10, SHOTS)
    m2_upper = gain[1]**2 * (1-c2_lo)/2
    inverse_mass = (2 * gap[0] * d2_lower, 2 * m2_upper / gap[0])
    mass = (1/inverse_mass[1], 1/inverse_mass[0])
    assert mass[0] > 0 and inverse_mass[0] < (g[:-1] @ g[1:]) < inverse_mass[1]

    # Reserve both signs of neutral recoil bin 2. On each accepted copy choose
    # one of two disjoint bond matchings, and read the complete signed current.
    q = 2*pi*2/10
    mean = float(g[:-1] @ g[1:]) * sin(q)
    signed_heralds = rng.multinomial(SHOTS, [gate, gate, 1-2*gate]).tolist()
    held = []
    for sign, trials in zip((1,-1), signed_heralds[:2], strict=True):
        plus = int(rng.binomial(trials, (1 + sign*mean)/2))
        signed_score = sign * (2*plus/trials - 1)
        low, high = bracket(signed_score, 2, trials)
        held.append(dict(sign=sign, plus=plus, minus=trials-plus,
                         signed_velocity_magnitude=bounds((gain[0]*low, gain[1]*high))))
    prediction = tuple(x*sin(q) for x in inverse_mass)
    for row in held:
        a0, a1 = row["signed_velocity_magnitude"]
        assert prediction[0] < a0 < a1 < prediction[1]
    return dict(
        field_energy_coefficient_in_thirds=str(field_gain/18), seed=seed,
        standard_copies=SHOTS, ground_preparation=[SHOTS,lower,ground],
        clock_calibrations=clocks, field_parked_charge_hop_calibration=dict(clicks=clicks, gain=bounds(gain)),
        grating_field_energy_coefficient_in_thirds=str(grating_gain/18),
        grating_time_in_full_turns=str(grating_turns), probability_per_nonzero_recoil_bin=round(gate, 12),
        beat_attempts_per_mark=BEAT_TRIALS, neutral_bin_one_doublet_near_plus_minus_other=beats,
        measured_dipole_frequency=bounds(gap), clipped_coordinate_limit=CLIP,
        flag_and_odd_flag_and_other_dark=[passed,other,dark],
        measured_first_dipole_strength_lower=floor(d2_lower*1e8)/1e8,
        two_step_positive_negative_miss=[a,b,z], measured_two_step_real=bounds((c2_lo,c2_hi)),
        inferred_inverse_impulse_mass=bounds(inverse_mass), inferred_impulse_mass=bounds(mass),
        exact_law_inverse_mass=round(float(g[:-1] @ g[1:]),10),
        exact_law_mass=round(1/float(g[:-1] @ g[1:]),10),
        measured_first_line_fraction_lower=floor((inverse_mass[0]/inverse_mass[1])*1e8)/1e8,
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
