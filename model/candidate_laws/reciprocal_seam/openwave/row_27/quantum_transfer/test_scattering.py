"""Independent number-state release and checks on the two remote sign pointers."""

from copy import deepcopy
import json
from math import factorial
from itertools import combinations

import numpy as np
import pytest
from scipy.linalg import expm
import sympy as sp

from model.candidate_laws.reciprocal_seam.openwave.row_27.quantum_transfer import native, scattering


def test_replay_accepts_only_complete_reproduced_count_tables():
    deposited = json.loads((scattering.HERE / "scattering.json").read_bytes())
    repeat = deepcopy(deposited)
    for panel, quadrature in (("vacuum/13/1/coherent/backward", 1), ("vacuum/19/3/which_word/forward", 0)):
        repeat["banks"][panel][quadrature]["positive_by_word"][1] -= 1
    scattering.verify_replay(repeat, deposited)
    repeat["banks"][panel][quadrature]["positive_by_word"][1] += 1
    with pytest.raises(ValueError, match="count banks"):
        scattering.verify_replay(repeat, deposited)
    repeat["banks"][panel][quadrature]["positive_by_word"][1] -= 1
    repeat["launches_per_quadrature"] -= 1
    with pytest.raises(ValueError, match="inference"):
        scattering.verify_replay(repeat, deposited)

    malformed = deepcopy(deposited)
    counts = malformed["banks"][panel][quadrature]["positive_by_word"]
    counts[1] = float(counts[1])
    with pytest.raises(ValueError, match="count banks"):
        scattering.verify_replay(malformed, deposited)


def fock_response(bench, cutoff, prep, mark, n, repeats):
    """Keep the contact qubit and three oscillator number indices, without paths."""
    numbers = np.arange(cutoff)
    factorial_root = np.sqrt([float(factorial(i)) for i in numbers])
    create = np.diag(np.sqrt(numbers[1:]), -1)

    def displace(vector, v):
        for axis, z in enumerate(v):
            d = expm(z * create - z.conjugate() * create.T)
            vector = np.moveaxis(np.tensordot(d, vector, axes=(1, axis)), 0, axis)
        return vector

    def rotate(vector, time):
        factors = bench.room.phase[:, None]**(time * numbers)
        return vector * np.einsum("i,j,k->ijk", *factors)

    def coherent(v):
        coeff = v[:, None]**numbers / factorial_root
        return np.exp(-np.vdot(v, v).real / 2) * np.einsum("i,j,k->ijk", *coeff)

    def split(home, away):
        return ((home + 1j * displace(away, -bench.kick)) / np.sqrt(2),
                (away + 1j * displace(home, bench.kick)) / np.sqrt(2))

    if prep == "odd":
        initial = coherent(bench.odd) - coherent(-bench.odd)
        initial /= np.linalg.norm(initial)
    else:
        initial = coherent(np.zeros(3))
    physical = displace(initial, bench.background[prep])
    incoming = displace(rotate(physical, bench.mark_time), bench.launch[mark])
    home, away = split(incoming, np.zeros_like(incoming))
    home, away = split(rotate(home, n), rotate(away, n) * np.exp(-1j * n * bench.detuning))
    beta, long_phase = bench.probe[repeats]
    return (
        [np.vdot(v, v).real for v in (home, away)],
        [np.vdot(home, displace(home, beta)), np.vdot(away, displace(away, beta)) * np.exp(1j * long_phase)],
    )


def test_fock_space_and_longitudinal_energy():
    bench = scattering.Bench()
    receipt = json.loads((scattering.HERE / "scattering.json").read_bytes())
    # Independent squared longitudinal work, in charge-thirds squared.
    np.testing.assert_allclose(bench.detuning, 37 / 17 * scattering.sender.H / (2 * scattering.sender.KAPPA))
    for prep, mark, n, repeats in (("vacuum", "idle", 19, 1), ("odd", "forward", 13, 3),
                                   ("odd", "backward", 13, 3)):
        expected = bench.experiment(prep, mark, n, "coherent", repeats)
        for cutoff in (9, 14):
            p, z = fock_response(bench, cutoff, prep, mark, n, repeats)
            np.testing.assert_allclose(p, expected[0], rtol=0, atol=1e-12)
            np.testing.assert_allclose(z, expected[1], rtol=0, atol=1e-7 if cutoff == 9 else 1e-12)
        key = scattering.panel_key(prep, n, repeats, "coherent", mark)
        p, z = np.asarray(p), np.asarray(z)
        independently_computed = np.r_[p[0], (p + z.real) / 2, (p + z.imag) / 2]
        np.testing.assert_allclose(np.asarray(receipt["computed_joint_probabilities_billionths"][key])
                                   / scattering.SCALE, independently_computed, atol=5.1e-10, rtol=0)


def test_scatterer_breaks_unconditional_displacement_covariance():
    data = json.loads((scattering.HERE / "scattering.json").read_bytes())
    estimates = data["marked_over_idle"]

    def computed_fringe(source, mark):
        key = scattering.panel_key("odd", 13, 3, source, mark)
        home, hx, ax, hy, ay = data["computed_joint_probabilities_billionths"][key]
        assert 0 <= hx <= home and 0 <= hy <= home
        assert 0 <= ax <= scattering.SCALE - home and 0 <= ay <= scattering.SCALE - home
        return complex(2 * (hx + ax) / scattering.SCALE - 1, 2 * (hy + ay) / scattering.SCALE - 1)

    idle = computed_fringe("coherent", "idle")
    assert abs(computed_fringe("coherent", "forward") / idle) > 1 + 15e-6
    assert abs(computed_fringe("coherent", "backward") / idle) < 1 - 7e-6
    for source in ("parked", "which_word"):
        idle = computed_fringe(source, "idle")
        for mark in ("forward", "backward"):
            assert abs(abs(computed_fringe(source, mark) / idle) - 1) < 2e-8

    f = estimates["odd/13/3/coherent/forward"]["all"]
    b = estimates["odd/13/3/coherent/backward"]["all"]
    assert f["modulus_billionths"][0] > scattering.SCALE > b["modulus_billionths"][1]
    for control in ("parked", "which_word"):
        comparison = estimates[f"odd/13/3/{control}/forward"]["all"]
        lo, hi = comparison["modulus_billionths"]
        assert lo <= scattering.SCALE <= hi
        assert f["phase_nanoradians"][1] < comparison["phase_nanoradians"][0]
    assert len(data["held_backward"]) == 8
    for direction in ("forward", "backward"):
        coherent = estimates[f"odd/13/3/coherent/{direction}"]["all"]
        copied = estimates[f"odd/13/3/which_word/{direction}"]["all"]
        modulus_low, modulus_high = coherent["modulus_billionths"]
        copied_low, copied_high = copied["modulus_billionths"]
        if direction == "forward":
            assert modulus_low > copied_high
            assert coherent["phase_nanoradians"][1] < copied["phase_nanoradians"][0]
        else:
            assert modulus_low <= copied_high and copied_low <= modulus_high
            assert coherent["phase_nanoradians"][0] > copied["phase_nanoradians"][1]
    for refusal in (None, (0.25j, 0.3)):
        assert scattering.transfer((0.6j, 0.01), refusal) is None


def test_native_rational_displacement_calibrations():
    bench = scattering.Bench()
    native = json.loads((scattering.HERE / "native.json").read_bytes())
    assert native["scatterer_contact"] == list(scattering.CONTACT)
    assert native["scatterer_exchanged_minus_parked_longitudinal_norm_squared"] == "37/17"
    for n in scattering.WAITS:
        rotation = bench.room.phase**n
        for mark in ("forward", "backward"):
            vectors = {"mark": rotation * bench.launch[mark], "entry": rotation * bench.kick,
                       "exit": bench.kick, "receiver": bench.probe[3][0]}
            calibrated = {f"{a}:{b}": round(2e12 * np.vdot(vectors[a], vectors[b]).imag)
                          for a, b in combinations(vectors, 2)}
            assert calibrated == native["scatterer_symplectic_trillionths"]["h1_3"][str(n)][mark]


def test_longitudinal_receiver_phase_from_native_charge_bookings():
    receipt = json.loads((scattering.HERE / "native.json").read_bytes())
    wiring = json.loads(scattering.sender.WIRING.read_bytes())
    _, _, sites, divergence, _ = scattering.sender.geometry(wiring)
    left, right, _, _, delta = receipt["scatterer_forward_inverse_gate_records"][0]
    moved_charge = sp.zeros(len(sites), 1)
    moved_charge[sites.index(left)] = delta
    moved_charge[sites.index(right)] = -delta

    # Fix one site's potential to zero and solve Gauss' law for the relocation.
    # Work differences depend only on potential differences at the receiver gates.
    laplacian = divergence * divergence.T
    potential = laplacian[:-1, :-1].inv() * moved_charge[:-1, :]
    potential = potential.col_join(sp.zeros(1, 1))
    assert laplacian * potential == moved_charge
    bookings = dict(zip(receipt["receiver_bookings"], receipt["stock_gate_records"]["probe"], strict=True))
    expected = {70: sp.Rational(-7, 204), 218: sp.Rational(-7, 68)}
    cross_energy = 0
    phase = 0
    bench = scattering.Bench()
    for tick in range(1, max(bookings) + 1):
        if tick in bookings:
            a, b, _, _, current = bookings[tick]
            cross_energy += current * (potential[sites.index(a)] - potential[sites.index(b)])
        phase -= cross_energy * sp.Rational(1, 3) / 18
        if tick in expected:
            assert cross_energy == 0
            assert phase == expected[tick]
            windings = 1 if tick == 70 else 3
            np.testing.assert_allclose(bench.probe[windings][1], float(phase), rtol=0, atol=1e-14)


def test_physical_incoming_fields_from_native_birth_and_booked_charge_histories():
    receipt = json.loads((native.HERE / "native.json").read_bytes())
    request, wiring = native.protocol()
    edges, _, _, _, boundary = native.geometry(wiring)
    boundary = np.asarray(boundary, dtype=float)
    bench = scattering.Bench()
    birth = receipt["birth_instrument"][receipt["retained_birth_native_index"]]
    routes = {"idle": {}}
    for route in ("forward", "backward"):
        bookings = sorted(request["bookings"][route].items())
        gates = receipt["stock_gate_records"][route]
        assert [tuple(gate[:2]) for gate in gates] == [pair for _, pair in bookings]
        routes[route] = dict(zip((tick for tick, _ in bookings), gates, strict=True))

    def deposit(electric, a, b, delta):
        electric[edges.index(tuple(sorted((a, b))))] += delta if a < b else -delta

    def incoming(preparation_route, marker_route):
        electric = np.array([n / d for n, d in request["gradient"]])
        magnetic = np.zeros(boundary.shape[1])
        deposit(electric, *receipt["birth_endpoints"], birth["changeThirds"])
        for route in (preparation_route, marker_route):
            for tick in range(1, 71):
                if tick in routes[route]:
                    a, b, _, _, delta = routes[route][tick]
                    deposit(electric, a, b, delta)
                magnetic -= (boundary.T @ electric) / 3
                electric += (boundary @ magnetic) / 3
        # Convert the final seam read into the producer's mode convention only here.
        transverse = np.linalg.lstsq(boundary, electric, rcond=None)[0]
        return bench.room.coords(transverse, magnetic)

    for marker in ("idle", "forward"):
        vacuum, = bench.prepared("vacuum", marker)
        np.testing.assert_allclose(vacuum.field, incoming("idle", marker), rtol=0, atol=2e-14)
        odd = bench.prepared("odd", marker)
        for path, route in zip(odd, ("forward", "backward"), strict=True):
            np.testing.assert_allclose(path.field, incoming(route, marker), rtol=0, atol=2e-14)


def test_unknown_input_reversal_identity_by_final_word():
    bench = scattering.Bench()
    # A different displaced cat with complex legs, outside the count-bank fit.
    bench.odd = np.array([.22-.13j, -.14+.21j, .09+.31j])
    bench.background["odd"] = np.array([.12+.05j, .07-.19j, .28+.1j])
    for n in scattering.WAITS:
        rotation = bench.room.phase**n
        u = (rotation - 1) * bench.kick
        for repeats in scattering.REPEATS:
            beta = bench.probe[repeats][0]
            angle = {}
            derotated = {}
            for m in scattering.MARKS:
                alpha = rotation * bench.launch[m]
                angle[m] = 2 * np.vdot(alpha, u).imag
                z = bench.experiment("odd", m, n, "coherent", repeats)[1]
                derotated[m] = z * np.exp(-2j * np.vdot(alpha, beta).imag)
            a = bench.experiment("odd", "idle", n, "which_word", repeats)[1]
            b = derotated["idle"] - a
            c = (derotated["forward"] - a - b * np.cos(angle["forward"])) / np.sin(angle["forward"])
            prediction = a + b * np.cos(angle["backward"]) + c * np.sin(angle["backward"])
            np.testing.assert_allclose(derotated["backward"], prediction, rtol=0, atol=1e-13)
