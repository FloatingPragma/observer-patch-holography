"""Derive the installed weak ladder from the 13-coordinate port response."""

from pathlib import Path
import runpy
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[3]
sys.path.insert(0, str(LAW))
import ports  # noqa: E402


def check(value, expected):
    np.testing.assert_allclose(value, expected, atol=1e-12, rtol=0)


def commutator(left, right):
    return left @ right - right @ left


def unit_generator(command):
    hermitian = 1j * ports.response(command)
    check(hermitian, hermitian.conj().T)
    scale = np.sqrt(np.trace(hermitian @ hermitian).real / 2)
    return hermitian / scale


def installed_ladder():
    # The spectral check proves this projector's rank and invariance using
    # integer coefficient pairs over Z[phi]. Use the same oriented chart.
    symmetry = runpy.run_path(str(LAW / "experiments/spectrometer/symmetry/read.py"))
    assert symmetry["sectors"]()["realProbeBlocks"] == [2, 3, 8]
    eye = np.eye(12)
    adjacency = np.zeros_like(eye)
    for i, ring in enumerate(ports.RINGS):
        adjacency[i, list(ring)] = 1
    p = (eye - eye[list(ports.OPPOSITE)]) @ (eye + adjacency / np.sqrt(5)) / 4
    check(p @ p, p)
    check(p.trace(), 3)
    z, neighbor = p[:, 0], p[:, 1]
    x = neighbor - z * ((neighbor @ z) / (z @ z))
    jz, jx = unit_generator(z), unit_generator(x)
    jy = commutator(jz, jx) / 1j
    check(jy, jy.conj().T)
    check(commutator(jx, jy), 1j * jz)
    check(commutator(jy, jz), 1j * jx)
    triplet = np.zeros((13, 13))
    triplet[:12, :12] = p
    check(jx @ jx + jy @ jy + jz @ jz, 2 * triplet)
    check(np.linalg.eigvalsh(jz), [-1] + [0] * 11 + [1])
    for j in (jx, jy, jz):
        check(triplet @ j @ triplet, j)
    return jx + 1j * jy, jz, triplet


def effects(raising, eta):
    up = eta * raising
    down = up.conj().T
    amplitudes = (up, down, up @ up, down @ down)
    result = tuple(k.conj().T @ k for k in amplitudes)
    # The unresolved outcome has a positive effect. Both ladder clicks can
    # therefore belong to the SAME instrument at the selected amplitude.
    complement = np.eye(len(up)) - result[0] - result[1]
    assert np.linalg.eigvalsh(complement).min() >= -1e-12
    return result


def reading(rho, matrices):
    values = np.asarray([np.trace(rho @ m) for m in matrices])
    check(values.imag, 0)
    return values.real


def main():
    raising, jz, triplet = installed_ladder()
    highest = (jz @ jz + jz) / 2
    lowest = (jz @ jz - jz) / 2
    middle = triplet - jz @ jz
    for projector in (highest, middle, lowest):
        check(projector @ projector, projector)
        check(projector.trace(), 1)
    singlet = np.zeros((13, 13))
    singlet[12, 12] = 1
    check(triplet @ singlet, 0)
    eta = 1 / 2
    tests = effects(raising, eta)
    up, down, twice_up, twice_down = tests
    check(up, 2 * eta**2 * (lowest + middle))
    check(down, 2 * eta**2 * (highest + middle))
    check(twice_up, 4 * eta**4 * lowest)
    check(twice_down, 4 * eta**4 * highest)
    check(twice_down - twice_up, 2 * eta**2 * (down - up))
    check(2 * eta**2 * down - twice_down, 4 * eta**4 * middle)
    mixture = (singlet + highest) / 2
    check(np.trace(mixture @ jz), 1 / 2)
    check(reading(mixture, tests), [0, 1 / 4, 0, 1 / 8])
    check(reading(highest, tests), [0, 1 / 2, 0, 1 / 4])
    check(reading(singlet, tests), [0, 0, 0, 0])
    # The doublet is the comparison representation, independently of the
    # port calculation above. Its lowering operator squares to zero.
    doublet_up = np.array([[0, 1], [0, 0]])
    doublet_tests = effects(doublet_up, eta)
    check(reading(np.diag([1, 0]), doublet_tests), [0, 1 / 4, 0, 0])
    print(
        "Weak Casimir: ten singlets and one triplet on the installed complexified cell."
    )
    print("Matched upper-doublet singles (up, down) = (0, 1/4).")
    print("Two down on one retained preparation: 1/8 installed, 0 doublet.")


if __name__ == "__main__":
    main()
