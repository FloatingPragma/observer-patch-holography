"""All-time reset ambiguity and an end-to-end signed-pulse instrument."""

from functools import cache
import json
from pathlib import Path

import numpy as np
from scipy.linalg import schur
from scipy.optimize import root
from scipy.special import logsumexp
from sympy import Matrix

from . import outer_ceiling as oc

OUT = Path(__file__).with_suffix(".json")
h = oc.nc.h
sr = h.h.family
ROWS = oc.m.ROWS
STOPS = (4, 6, 10, 12, 14, 16, 20, 22, 24)
RESET = (4, 6, 8, 10, 12, 14, 16)
SCALE = 10**10
PRIME = 65521


def packed(x):
    return np.rint(SCALE * np.asarray(x)).astype(int).tolist()


def discarded(x, side):
    squares = ROWS[side]
    return sum(x[np.ix_(i, i)] for i in squares)


def step(x, k):
    """Unnormalized visit on a density or signed difference."""
    for edge in (k, k + 2):
        swap = oc.m.SWAPS[edge]
        x = x + 1j * x[swap]
        x = x - 1j * x[:, swap]
    return x


def start(x, pulse):
    if pulse:
        r = np.repeat([1, 0, 0], 81)
        return 1j * (r[:, None] - r) * x
    return np.kron(np.diag([2, -1, -1]), discarded(x, 0))


def responses(x, pulse, mod=False):
    """In exact mode return numerators modulo PRIME without scaling."""
    z = start(x, pulse)
    out = []
    for n in range(1, 25):
        z = step(z, (n - 1) % 2)
        if mod:
            z = z.real % PRIME + 1j * (z.imag % PRIME)
        else:
            z = z / 4
        if n % 2 == 0:
            y = np.trace(z[::3, ::3]).real
            out.append(int(y) % PRIME if mod else y / (1 if pulse else 2))
    return np.array(out)


def moments():
    a, b = sr.o.model()[1]
    z = np.rint(2520 * sr.o.mean_plane()) + 0j
    basis = [z]
    for _ in range(5):
        z = (4 * b @ a) @ z
        basis.extend((z + z.conj().T, (z - z.conj().T) / 1j))
    assert np.max(abs(np.array(basis))) < 2**23
    assert all(np.array_equal(v, v.round()) for v in basis)
    return basis


def exact():
    """Full ranks by nonzero minors mod a prime. Upper bound by exact Gram."""
    basis = moments()
    normal = np.array([int(z.trace().real) for z in basis])
    reset = np.stack([responses(x, False, True) for x in basis])
    phase = np.stack([responses(x, True, True) for x in basis])

    def minor(names, table):
        cols = [n // 2 - 1 for n in names]
        mat = Matrix(np.column_stack((normal, table[:, cols])))
        ids = list(range(8)) if len(names) == 7 else [i for i in range(11) if i != 9]
        return int(mat[ids, :].det()) % PRIME

    checks = [
        minor(RESET, reset),
        minor(STOPS, phase),
        minor(tuple(range(4, 21, 2)), phase),
    ]
    assert all(checks), checks

    def flattened(z):
        items = [discarded(y, i).ravel() for y in (z, step(z, 0)) for i in (0, 4)]
        t = np.concatenate(items)
        return np.r_[t.real, t.imag].astype(np.int64)

    rows = np.stack([flattened(z) for z in basis])
    gram = Matrix(
        11,
        11,
        lambda i, j: sum(
            int(x) * int(y) for x, y in zip(rows[i], rows[j], strict=True) if x and y
        ),
    )
    assert gram.rank() == 8
    return dict(
        reset_reduction_rank=8,
        modulus=PRIME,
        reset_minor=checks[0],
        signed_minor=checks[1],
        early_signed_minor=checks[2],
    )


@cache
def lines():
    """Calibrate the ten stationary multiplets in a stable order."""
    _, (a, b) = sr.inputs()
    _, v = np.linalg.eigh(sr.o.mean_plane())
    v = v[:, -192:]
    t, q = schur(v.conj().T @ b @ a @ v, output="complex")
    angles = t.diagonal()
    groups = []
    for z in angles:
        if not any(abs(z - w) < 1e-7 for w in groups):
            groups.append(z)
    assert len(groups) == 10
    bank = []
    for z in sorted(groups, key=lambda y: (round(y.real, 8), round(y.imag, 8))):
        u = v @ q[:, abs(angles - z) < 1e-7]
        rank = u.shape[1]
        density = u @ u.conj().T / rank
        assert np.linalg.norm(b @ a @ u - z * u) < 1e-11
        bank.append((density, rank))
    return np.array([z for z, _ in bank]), np.array([d for _, d in bank])


def weights(rho):
    x, ranks = lines()
    w = np.einsum("ijk,kj->i", x, rho).real * ranks
    assert np.linalg.norm(np.tensordot(w, x, axes=1) - rho) < 2e-11
    return w


@cache
def matrix(pulse, stops):
    bank, _ = lines()
    return np.column_stack(
        (
            np.ones(10),
            np.stack([responses(z, pulse) for z in bank])[:, np.array(stops) // 2 - 1],
        )
    )


@cache
def fit():
    """Maximum entropy compatible with all endpoint replacements."""
    bank, d = lines()
    r = sr.inputs()[0]["reference"]
    p = weights(r)
    A = matrix(False, RESET)
    u, _, _ = np.linalg.svd(A, full_matrices=True)
    kernel = u[:, 8:]

    def gradient(t):
        q = p + kernel @ t
        return kernel.T @ np.log(q / d)

    opt = root(gradient, [0, 0], tol=1e-11)
    assert np.linalg.norm(gradient(opt.x)) < 1e-10
    q = p + kernel @ opt.x
    assert min(q) > 0.006
    dual = np.linalg.lstsq(A, -np.log(q / d), rcond=None)[0]
    val = A @ dual
    upper = logsumexp(np.log(d) - val) + p @ val
    gain = oc.nc.entropy(q, d) - oc.nc.entropy(p, d)
    assert abs(upper - oc.nc.entropy(q, d)) < 1e-11
    control = np.tensordot(q, bank, axes=1)
    for z in (control - r, step(control - r, 0) / 4):
        for i in (0, 4):
            assert np.linalg.norm(discarded(z, i)) < 1e-11
    return control, dual, gain


def held(rho, gates):
    """Observer 481's return at count four, with the first outcome retained."""
    U = np.linalg.matrix_power(gates[1] @ gates[0], 2)
    return float(
        sum(
            np.trace(
                U[np.ix_(block, block)]
                @ rho[np.ix_(block, block)]
                @ U[np.ix_(block, block)].conj().T
            ).real
            for block in ROWS[2]
        )
    )


def read():
    from . import nested_stress as stress

    trials, gates = sr.inputs()
    control, dual, gain = fit()
    ref = trials["reference"]
    p = weights(ref)
    bank, d = lines()
    K = -np.log(p / d)
    mat = matrix(True, STOPS)
    coeff = np.linalg.solve(mat, K)
    hold = np.linalg.solve(mat, np.array([held(z, gates) for z in bank]))
    assert np.linalg.norm(mat @ coeff - K) < 1e-10
    assert sum(abs(coeff[1:])) < 55.43 and sum(abs(hold[1:])) < 16.79
    assert max(abs(responses(control - ref, False))) < 1e-12
    direction = stress.direction(3) / stress.DEN
    checks = {}
    predict = np.linalg.solve(mat, matrix(True, (18,))[:, 1])
    for name, x in [
        ("reference", ref),
        ("weak", trials["one_percent"]),
        ("second_harmonic", trials["second_harmonic"]),
        ("max_hidden", control),
        ("price_minus", ref - direction),
        ("price_plus", ref + direction),
    ]:
        observed = responses(x, True)
        b = np.r_[1, observed[np.array(STOPS) // 2 - 1]]
        w = weights(x)
        h4 = held(x, gates)
        price = b @ coeff - p @ K
        assert abs(h4 - b @ hold) < 1e-10 and abs(price - (w - p) @ K) < 1e-10
        assert abs(b @ predict - observed[8]) < 1e-10
        entropy = oc.nc.entropy(w, d) - oc.nc.entropy(p, d)
        assert min(w) > 0 and abs(price - entropy - w @ np.log(w / p)) < 1e-10
        checks[name] = dict(
            signed_even=packed(observed),
            weights=packed(w),
            held_four=packed(h4),
            entropy_change=packed(entropy),
            modular_change=packed(price),
        )
    return dict(
        chart=json.loads(oc.nc.OUT.read_bytes())["chart"],
        scale=SCALE,
        pulse_stops=list(STOPS),
        reset_stops=list(RESET),
        rank=exact(),
        d=d.tolist(),
        entropy_gain=packed(gain),
        reset_certificate=packed(dual),
        score=packed(coeff),
        held_score=packed(hold),
        at_eighteen=packed(predict),
        readings=checks,
        physical_area=None,
        proper_volume=None,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
