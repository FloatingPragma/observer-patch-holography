"""Electric phase differences on a grounded chart, certified by elimination."""

from hashlib import sha256
from math import exp

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import splu

P = 15_485_863
BALANCE = (3583, 3582, 3579)


def phases(s):
    """One row per possible launch, one column per charge (colour and lower)."""
    assert sorted(s.full.owners) == list(range(len(s.g))) and s.level == 4
    ids = np.delete(np.arange(len(s.g)), BALANCE[0])
    a, b = np.array(s.full.seams).T
    graph = csr_matrix((np.ones(len(a)), (a, b)), shape=(len(s.g),) * 2)
    graph = graph + graph.T
    assert np.all(graph @ np.ones(len(s.g)) == 3)
    lap = -graph
    lap.setdiag(3)
    grounded = lap[ids, :][:, ids].tocsc()
    # Floating point determines only the variable order.
    order = np.argsort(splu(grounded, permc_spec="MMD_AT_PLUS_A").perm_c)
    ids = ids[order]
    matrix = grounded[order, :][:, order].astype(np.int64).toarray(order="C")
    ext = np.asarray([[1, 1, -3], [1, 1, 1]]).T
    source = np.zeros((len(s.g), 2), dtype=np.int64)
    source[list(BALANCE)] = ext
    rhs = source[ids].copy()
    n = len(ids)
    assert n * P**2 < 2**62
    assert all(P % i for i in range(2, int(P**0.5) + 1))
    steps = []
    for i in range(n):
        inv = pow(int(matrix[i, i]), -1, P)
        js = np.flatnonzero(matrix[i, i + 1 :]) + i + 1
        cols = np.ix_(js, js)
        v = (matrix[i, js] * inv) % P
        sub = (matrix[cols] - np.outer(v, matrix[i, js])) % P
        # All later neighbours are now a clique. Explicitly check no
        # modular cancellation hides an inverse entry needed in reverse.
        assert np.all(sub)
        matrix[cols] = sub
        rhs[js] = (rhs[js] - np.outer(v, rhs[i])) % P
        steps.append((js, inv, v))

    # Diagonals of the inverse, by reversing the Schur complements.
    for i in range(n - 1, -1, -1):
        js, inv, v = steps[i]
        cross = -(v @ matrix[np.ix_(js, js)]) % P
        matrix[i, js] = matrix[js, i] = cross
        diag = inv - cross @ v
        sol = rhs[i] * inv - v @ rhs[js]
        rhs[i] = sol % P
        matrix[i, i] = diag % P
    test = grounded.astype(np.int64) @ rhs[np.argsort(order)]
    assert not np.any((test - source[np.sort(ids)]) % P)
    diag = matrix.diagonal()
    q = np.asarray([1, -3])
    values = np.zeros_like(source)
    values[ids] = q * q * diag[:, None] + 2 * q * rhs
    return values % P


def audit(s):
    values = phases(s)
    edges = np.array([e for e in s.full.seams if not set(e).intersection(BALANCE)])
    delta = (values[edges[:, 0]] - values[edges[:, 1]]) % P
    assert np.all(delta)
    return dict(
        prime=P,
        parked=list(BALANCE),
        links=len(edges),
        phases_mod_p_sha256=sha256(values.astype("<i8").tobytes()).hexdigest(),
        unresolved={
            str(q): edges[column == 0].tolist()
            for q, column in zip((1, -3), delta.T, strict=True)
        },
    )


def receiver(s, vac, omega):
    """First-order contact amplitudes, all photons included, at finite waits."""
    assert 10 in s.g[57] and not set(s.g[57]).intersection(s.g[10])
    assert not set(BALANCE).intersection([*s.g[57], *s.g[10]])
    a, b = np.array(s.full.seams).T
    A = csr_matrix((np.ones(len(a)), (a, b)), shape=(len(s.g),) * 2)
    lap = -A - A.T
    lap.setdiag(3)
    solve = splu(lap[1:, 1:].tocsc()).solve

    def phase(i):
        rho = np.zeros(len(s.g))
        rho[list(BALANCE)] = 1
        rho[i] = -3
        return rho[1:] @ solve(rho[1:]) / 108

    shift = phase(10) - phase(57)
    assert 0 < shift < 1e-3
    # Radiative occupation means after this one hop. Opposite electric
    # orientation changes no occupation. Positive c2 angles lie in (0,π/3).
    mu = 9 * vac.kick(57, 10) ** 2 / 36
    theta = np.arcsin(omega / 3)
    turn = np.exp(1j * theta)
    horizon = round(2 * np.pi / shift)
    tau = 1 / 200
    z = 1.5 * tau
    remainder = exp(z) * z**3 / 6
    orders = {1, 256, round(horizon / 2), horizon}
    phase_vector = np.ones_like(turn)
    autocorrelation = np.empty(horizon, dtype=complex)
    for lag in range(horizon):
        autocorrelation[lag] = np.exp(mu @ (phase_vector - 1))
        phase_vector *= turn

    def arrival(n, offset):
        k = np.arange(1, n)
        cross = ((n - k) * np.exp(1j * k * offset)) @ autocorrelation[1:n]
        scale = (n + 2 * cross.real) / n**2
        assert 0 <= scale <= 1 + 1e-10
        magnitude = tau * np.sqrt(scale) / 2
        return [max(0, magnitude - remainder) ** 2, (magnitude + remainder) ** 2]

    bank = [
        dict(records=n, ordinary=arrival(n, shift), remove_static_phase=arrival(n, 0))
        for n in sorted(orders)
    ]
    assert (
        bank[-1]["ordinary"][1] < 1.0e-12
        and bank[-1]["remove_static_phase"][0] > 5.0e-6
    )
    return dict(
        launch=57,
        receiver=10,
        charge=-3,
        phase_delta=shift,
        total_gain=tau,
        omitted_amplitude=remainder,
        readings=bank,
    )
