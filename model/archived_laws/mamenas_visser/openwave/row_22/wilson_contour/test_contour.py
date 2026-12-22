"""Direct path-analyser and local-frame checks for the finite contour."""
import itertools
import math

import numpy as np
from model.candidate_laws.mamenas_visser import candidate as law
from .measure import ACTIVE, EYE, overlap


def test_source_booking_probabilities_and_independent_matched_arm_recombination():
    colour = law.SECTORS[0]/3
    plus = (1 + np.trace(colour @ colour).real)/2
    active = sum(math.prod(plus if s else 1-plus for s in bits)
                 for bits in itertools.product(range(2), repeat=3)
                 if sum(bits[:2]) > 2*bits[2])
    assert math.isclose(active, ACTIVE)
    near, far, link = [sum(law.seam_kraus(edge, math.sqrt(2)))[:3,:3]
                       for edge in ((0,1), (1,8), (0,1))]
    omega = EYE.ravel()/math.sqrt(3)
    avg = np.zeros(3)
    for early, late in itertools.product((False, True), repeat=2):
        weight = math.prod(ACTIVE if s else 1-ACTIVE for s in (early, late))
        ea = np.kron((far if early else EYE) @ link, EYE) @ omega
        la = np.kron(link @ (near if late else EYE), EYE) @ omega
        # Both coherent histories terminate at the same address, with an enrolled path qubit.
        # The X/Y ports measure the real/imaginary parts of <late|early>.
        for k, phase in enumerate((1, -1j)):
            avg[k] += weight*(np.linalg.norm(la+phase*ea)**2 - np.linalg.norm(la-phase*ea)**2)/4
        avg[2] += weight
    w = overlap(link, (1-ACTIVE)*EYE + ACTIVE*near, (1-ACTIVE)*EYE + ACTIVE*far)
    np.testing.assert_allclose(avg, [w.real, w.imag, 1], atol=2e-14)


def test_gauge_frames_cancel_and_local_centre_control_survives():
    rng = np.random.default_rng(406273)
    def local_frame():
        matrix = rng.normal(size=(3,3)) + 1j*rng.normal(size=(3,3))
        return np.linalg.qr(matrix)[0]
    ga, gb, l, a, b = [local_frame() for _ in range(5)]
    w = overlap(l, a, b)
    np.testing.assert_allclose(overlap(gb@l@ga.conj().T, ga@a@ga.conj().T, gb@b@gb.conj().T), w)
    omega = np.exp(2j*np.pi/3)
    new = sum(weight*overlap(l,a,z*b) for z,weight in ((1,2/3),(omega,1/6),(omega.conjugate(),1/6)))
    np.testing.assert_allclose(new,w/2)
