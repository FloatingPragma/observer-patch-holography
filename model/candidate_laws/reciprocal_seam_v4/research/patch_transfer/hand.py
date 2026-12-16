"""Anonymous tomography of the local v4 booked hand on an isolated holder."""

from pathlib import Path
import numpy as np
import sympy as sy
from scipy.linalg import expm, logm
from model.executable_model import carrier
from ... import booked_hand

N = 2**29
DT = np.pi / 6
M = 12
SEED = 202612161809
RADIUS = np.sqrt(np.log(2 * 1024 / 0.001) / (2 * N)) + 1e-10
HERE = Path(__file__).resolve().parent


def anonymous(counts):
    # The inputs give anonymous port labels and contrasted launches only.
    # Recover U with the constant-vector phase fixed to 1.
    r = np.asarray(counts)
    assert r.shape == (M, 4, M) and (r.sum(axis=2) == N).all()
    v = ((r[:, 0] - r[:, 1]) - 1j * (r[:, 2] - r[:, 3])).T / N
    estimate = np.ones((M, M)) / M + np.sqrt(M - 1) / 2 * v
    radius = M * np.sqrt(2 * (M - 1)) * RADIUS
    H = (1j * logm(estimate) / DT).real
    C = np.rint(H * 2).astype(int)
    valid = (C == 0) | (C == -1) | np.eye(M, dtype=bool)
    if not (
        valid.all()
        and (C == C.T).all()
        and (C.sum(axis=1) == 0).all()
        and C.diagonal().max() <= 5
    ):
        raise ValueError("Outside the declared booked uniform-hop class")
    A = C / 2
    dist = np.linalg.norm(expm(-1j * DT * A) - estimate)
    lip = 5 / (2 * np.sin(5 * DT / 2))
    if dist > radius or lip * (dist + radius) >= 0.5:
        raise ValueError("No unique calibrated hand in the declared class")
    # Exact projector and multiplicity from the recovered integer matrix.
    L = sy.Matrix(C.tolist())
    spectrum = L.eigenvals()
    lam = sorted(spectrum, key=float)[1]
    P = sy.eye(M)
    for eigenvalue in spectrum:
        if eigenvalue != lam:
            P = P * (L - eigenvalue * sy.eye(M)) / (lam - eigenvalue)
    P = P.applyfunc(sy.simplify)
    assert (P**2 - P).applyfunc(sy.simplify).is_zero_matrix
    assert (L * P - lam * P).applyfunc(sy.simplify).is_zero_matrix
    assert P.trace() == spectrum[lam] == 3 and set(P.diagonal()) == {sy.Rational(1, 4)}
    return A, dict(
        slow_rate=str(lam / 2),
        multiplicity=int(P.trace()),
        gram=np.array(4 * P, float),
        unitary_frobenius_error=dist,
        bound=radius,
        operator_ambiguity=lip * (dist + radius),
    )


def sample(rng, t):
    rates = np.round(t, 12)
    return rng.multinomial(N, rates / rates.sum(axis=-1, keepdims=True))


def experiment():
    rng = np.random.default_rng(SEED)
    hidden = rng.permutation(M)
    h = booked_hand.generator(carrier.cell())[np.ix_(hidden, hidden)]
    # Source and complete detection are supplied extensions of the archived
    # port-zero instrument at a fixed owner. No coordinates enter the reader.
    U = expm(-1j * DT * h)
    u = np.ones(M) / np.sqrt(M)
    b = (np.eye(M) - np.ones((M, M)) / M) * np.sqrt(M / (M - 1))
    y = np.array([[(u + a * j) / np.sqrt(2) for a in (1, -1, 1j, -1j)] for j in b])
    data = sample(rng, abs(y @ U.T) ** 2)
    A, report = anonymous(data)
    assert np.array_equal(A, h)
    held = {}
    for k in [2, 3]:
        raw = sample(rng, abs(np.linalg.matrix_power(U, k)) ** 2)
        error = np.max(abs(raw / N - abs(expm(-1j * DT * k * A)) ** 2))
        assert error < RADIUS
        held[str(k)] = dict(raw=raw, max_error=error)
    # An alternative with only two slow directions misses the normalized
    # Gram by at least four in Frobenius norm, since Gram=4P.
    norm = np.linalg.svd(report["gram"], compute_uv=False)
    assert abs(norm[2] - 4) < 1e-12 and norm[3] < 1e-12
    # Sharp reports alone leave the reversed hand possible.
    signed = abs(y @ U.T) ** 2
    wrong = abs(y @ U.conj().T) ** 2
    assert np.max(abs(data / N - signed)) < RADIUS
    miss = np.max(abs(data / N - wrong))
    assert miss > 100 * RADIUS
    # Independently reproduce the supplied clock launches for owner 5 after
    # revealing just the reader's label. Check against the archived clock model.
    port = int(np.flatnonzero(hidden == 0)[0])
    bright = report["gram"][:, port] / 2
    exposures = [98, 182]
    arm = (u[:, None] + bright[:, None] * [1, 1j]) / np.sqrt(2)
    at_port = np.array(
        [abs((expm(-1j * t * DT * A) @ arm)[port]) ** 2 for t in exposures]
    )
    phase = (5 - np.sqrt(5)) * DT * np.array(exposures) / 2
    formula = 1 / 6 + np.stack([np.cos(phase), np.sin(phase)], axis=1) / (
        4 * np.sqrt(3)
    )
    assert np.max(abs(formula - at_port)) < 1e-12
    return dict(
        registered="Level 1 owner 5, local booked one-stock hand",
        scope="simulated sharp and coherent settings",
        release="20261203-electric-seams-v1",
        manifest="af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3",
        seed=SEED,
        samples=N,
        risk=0.001,
        rate_error=RADIUS,
        counts=data,
        certificate=report,
        held=held,
        opposite_hand_miss=miss,
        rank_two_minimum=4,
        port_zero=port,
        exposures=exposures,
        clock_predictions=at_port,
    )


if __name__ == "__main__":
    from .transfer import dumps

    print(dumps(experiment()), end="")
