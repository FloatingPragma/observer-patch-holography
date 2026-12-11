"""Independent number-state release and checks on the two remote sign pointers."""

import json
from math import factorial
from itertools import combinations

import numpy as np
from scipy.linalg import expm

from model.candidate_laws.reciprocal_seam.openwave.row_27.quantum_transfer import scattering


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
    # Independent squared longitudinal work, in charge-thirds squared.
    np.testing.assert_allclose(bench.detuning, 37 / 17 * scattering.sender.H / (2 * scattering.sender.KAPPA))
    for prep, mark, n, repeats in (("vacuum", "idle", 19, 1), ("odd", "backward", 13, 3)):
        expected = bench.experiment(prep, mark, n, "coherent", repeats)
        for cutoff in (9, 14):
            p, z = fock_response(bench, cutoff, prep, mark, n, repeats)
            np.testing.assert_allclose(p, expected[0], rtol=0, atol=1e-12)
            np.testing.assert_allclose(z, expected[1], rtol=0, atol=1e-7 if cutoff == 9 else 1e-12)


def test_scatterer_breaks_unconditional_displacement_covariance():
    data = json.loads((scattering.HERE / "scattering.json").read_bytes())
    estimates = data["marked_over_idle"]
    f = estimates["odd/13/3/coherent/forward"]["all"]
    b = estimates["odd/13/3/coherent/backward"]["all"]
    assert f["modulus_billionths"][0] > scattering.SCALE > b["modulus_billionths"][1]
    for control in ("parked", "which_word"):
        comparison = estimates[f"odd/13/3/{control}/forward"]["all"]
        lo, hi = comparison["modulus_billionths"]
        assert lo <= scattering.SCALE <= hi
        assert f["phase_nanoradians"][1] < comparison["phase_nanoradians"][0]
    assert len(data["held_backward"]) == 8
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
