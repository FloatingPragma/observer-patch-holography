"""Full three-outcome regional quantum entropy vs the BD pulse.

Each read after an unmarked delay uses a fresh guarded release. Diagonal,
current and exchange quadratures use only position queries on the guarded
pair and its vacant neighbour. No tomography of the surrounding register.
"""

import json
from math import log

import numpy as np
from scipy.sparse.linalg import expm_multiply

from . import free as f
from . import ordered as o


def measure(z, q, pos, v):
    # Charge guard only. Project BD occupancy to excise AC coherence. The two
    # active alternatives share a vacant A. The exterior colour is recorded
    # in neither the detector nor the selection.
    B = np.flatnonzero(q & pos[:, 4])
    D = z.swaps[o.EDGES.index(7)][B]
    assert len(B) == 6 and pos[D, 5].all()
    P = v[B]
    Q = v[D]
    pb = (abs(P) ** 2).sum(axis=0)
    pd = (abs(Q) ** 2).sum(axis=0)
    g = (abs(v[q]) ** 2).sum(axis=0)
    # AB acts before BD. Read imbalance at BD after one auxiliary
    # sharp-free AB step then one BD step, retaining losses to A.
    t = (1 - 1j) / 2
    s = (1 + 1j) / 2

    def difference(P, Q):
        return np.sum(abs(t * P + s * Q) ** 2 - abs(s * P + t * Q) ** 2, axis=0)

    one = difference(P, Q)
    aux = difference(t * P, Q)
    xx = one - 2 * aux
    yy = -one
    assert np.max(abs(xx + 1j * yy - 2 * (P.conj() * Q).sum(axis=0))) < 2e-13
    block = np.zeros((v.shape[1], 3, 3), complex)
    block[:, 0, 0] = g - pb - pd
    block[:, 1, 1] = pb
    block[:, 2, 2] = pd
    block[:, 2, 1] = (xx + 1j * yy) / 2
    block[:, 1, 2] = block[:, 2, 1].conj()
    return block, np.stack([g, pb, pd, one, aux], axis=1)


N = np.diag([0.0, 1.0, 1.0])
X = np.array([[0, 0, 0], [0, 0, 1], [0, 1, 0]])
Y = np.array([[0, 0, 0], [0, 0, -1j], [0, 1j, 0]])
Z = np.diag([0.0, 1.0, -1.0])
PULSE = N - X
BASIS = (N, X, Y, Z)


def dot(a, b):
    return np.trace(a @ b).real


def response(block):
    g = np.trace(block, axis1=1, axis2=2).real
    ref = block.mean(axis=0) / g.mean()
    tangent = (block - g[:, None, None] * ref) / g.mean()
    eig, vec = np.linalg.eigh(ref)
    assert min(eig) > 1e-6
    modular = vec @ np.diag(-np.log(eig)) @ vec.conj().T
    calibrated = modular - np.eye(3) * modular[0, 0].real
    coeff = np.array([dot(calibrated, M) / 2 for M in BASIS])
    assert (
        np.max(abs(calibrated - np.einsum("i,ijk->jk", coeff, np.array(BASIS)))) < 1e-12
    )
    scores = np.array([[dot(r, M) for r in tangent] for M in BASIS])
    S = coeff @ scores
    energy = scores[0] - scores[1]
    rate = S @ o.DERIV
    shift = energy @ o.DERIV
    # Is there an energy-only calibration for all normalized launch changes?
    if np.linalg.norm(energy) > 1e-10:
        beta = float(S @ energy / (energy @ energy))
        excess = S - beta * energy
    else:
        beta = None
        excess = S
    answer = {
        "reference_eigenvalues": eig.tolist(),
        "weights_N_X_Y_Z": coeff.tolist(),
        "input_slope": S.tolist(),
        "pulse_slope": energy.tolist(),
        "fair_entropy": rate,
        "fair_action": shift,
        "best_nats_per_pulse": beta,
        "unexplained_norm": np.linalg.norm(excess),
        "commutator_norm": np.linalg.norm(PULSE @ ref - ref @ PULSE),
    }
    if np.linalg.norm(excess) > 1e-6:
        control = excess / max(abs(excess))
        assert abs(np.sum(control)) < 1e-9 and abs(energy @ control) < 1e-9
        answer["no_energy"] = {"direction": control.tolist(), "S": float(S @ control)}
    return answer


def build():
    z, q, pos, u = f.setup()
    ops = [f.pulse.generator(z, layer) for layer in z.layers]
    out = {}
    for n in range(1, 9):
        for t, op in enumerate(ops):
            if t == len(ops) - 1:
                block, moments = measure(z, q, pos, u)
                out[n] = {**response(block), "readings": moments.tolist()}
                diag = block * np.eye(3)
                out[n]["sharp_before"] = response(diag)["fair_entropy"]
                if n == 1:
                    assert abs(out[n]["fair_entropy"] - 0.5 * log(2)) < 1e-12
            u = expm_multiply(op, u)
    return {"manifest": f.e.s.stream.PIN, "responses": out}


if __name__ == "__main__":
    print(json.dumps(build(), indent=2))
