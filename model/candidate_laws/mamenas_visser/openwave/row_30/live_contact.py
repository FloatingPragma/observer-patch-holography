"""Can fresh native bookings turn the sign of a spatial phase into a local arrival?"""
import math
from itertools import product

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.experiments.mamenas_visser.defect_field import EDGE
from ..clock_readout import signed_error
from ..row_02.acquisition import histogram, mode_frame, projector

SIGNS = tuple(product((1, -1), repeat=3))
SHOTS = 2**20


def joint_read(phase, coupling):
    vacuum, circular = mode_frame(EDGE, 0, math.sqrt(2))
    left, right = np.kron(circular, vacuum), np.kron(vacuum, circular)
    rho = projector((left + phase * right) / math.sqrt(2))
    a, b = law.marginals(rho)
    plus = np.array([(1 + law.probability(x, y)) / 2 for x, y in ((a, a), (b, b), (a, b))])
    detectors = [projector(circular), projector(vacuum), projector(circular.conj()), law.SECTORS[1]]
    effects = np.array([[np.kron(x, y) for y in detectors] for x in detectors])
    swap = np.eye(36).reshape(6, 6, 36).swapaxes(0, 1).reshape(36, 36)
    mixer = (np.eye(36) - 1j * swap) / math.sqrt(2)
    distributions = []
    for s in (0.0, math.sqrt(2)):
        delivered = law.channel(law.pair_kraus(law.seam_kraus(EDGE, s)), rho)
        if coupling and s:
            delivered = mixer @ delivered @ mixer.conj().T
        distributions.append(np.trace(effects @ delivered, axis1=-2, axis2=-1).real)
    out = []
    for signs in SIGNS:
        weight = np.prod(np.where(np.array(signs) == 1, plus, 1 - plus))
        i, j, k = signs
        out.append(weight * distributions[int(i + j - 2*k > 0)])
    return np.array(out)


def live_comparison(seed):
    rng = np.random.default_rng(seed)
    arms = {}
    for name, coupled in (("native", False), ("partial_swap", True)):
        banks = []
        rates = []
        for phase in (1j, -1j):
            prob = joint_read(phase, coupled)
            bank = histogram(rng, prob, SHOTS)
            banks.append(bank)
            # Each owner reads only its first circular level; the tape and other owner are marginalized.
            rates.append([prob[:, 0, :].sum(), np.array(bank["draws"])[:, 0, :].sum() / SHOTS])
        exact, measured = np.subtract(*rates)
        radius = signed_error(SHOTS, 4096)
        if abs(exact - measured) > radius or (abs(exact) > 1e-12 if not coupled else measured - radius <= 0.2):
            raise ArithmeticError("local spatial-phase discrimination or its moving control failed")
        arms[name] = {"plus_i_minus_i_banks": banks, "computed_left_arrival_difference": exact,
                      "left_arrival_difference_99": [measured - radius, measured + radius]}
    return {"seed": seed, "shots": SHOTS, "swap_order_aa_bb_ab": SIGNS,
            "terminal_levels": ["circular", "axial", "conjugate", "other_sector"], "arms": arms}
