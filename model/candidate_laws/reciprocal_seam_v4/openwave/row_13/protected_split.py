"""A calibrated low-cost preparation on the signed-ten guide."""

from itertools import combinations
import json
from pathlib import Path

import numpy as np
from scipy.sparse import coo_matrix, diags, eye, kron
from scipy.sparse.linalg import eigsh

from . import escape as e
from .fragment_meter import G, LAYERS
from .reader import measure


def layout():
    """Uniform neutral ranks. Use 0 for a neutral seat of either species."""
    data, spaces, ids = e.m.sector(12)
    initial = e.setup(data, spaces, ids)[0]
    w, stride, _, cuts = data
    w = np.where(w == 4, 0, w)
    codes, ix, ranks = np.unique(w @ stride, return_index=True, return_inverse=True)
    assert (np.bincount(ranks) == 6).all()
    projected = np.zeros((len(ix), 5, 6))
    # The original launches have one common neutral order, weight 1/6 in K=1.
    np.add.at(projected, ranks, initial.real)
    launch = projected.reshape(-1, 6)
    np.testing.assert_allclose(launch.T @ launch, np.eye(6), rtol=0, atol=1e-14)
    return (w[ix], stride, codes, cuts[ix]), launch


def advance(data):
    """step(v,n) advances the columns in place from count n to n+1."""
    swaps, _ = e.projection()
    turns = [(np.eye(5) + s - 1j * (np.eye(5) - s)) / 2 for s in swaps]
    gates = [e.m.gate(k, data, turns) for k in range(11)]
    phase = np.exp(-1j * np.sum(data[3] ** 2, axis=1) / 108)

    def step(v, n):
        view = v.reshape(len(phase), 5, -1)
        assert np.shares_memory(view, v)
        view *= phase[:, None, None]
        for k in LAYERS[n % 4]:
            gates[k](view)

    return step


def costs(data):
    """Each visit price on its own input, including waiting electric costs."""
    w, stride, codes, cuts = data
    rank = np.cumsum(w == 1, axis=1)
    swaps, _ = e.projection()
    rows = np.arange(len(w))
    q = np.sum(cuts**2, axis=1)
    for layer in LAYERS:
        a = diags(q / 108)
        sign = np.zeros((len(w), 5))
        for k in layer:
            new = codes + (w[:, k + 1] - w[:, k]) * (stride[k] - stride[k + 1])
            col = codes.searchsorted(new)
            assert np.array_equal(codes[col], new)
            swap = coo_matrix((np.ones(len(w)), (rows, col)), shape=a.shape)
            a = a + G * (eye(len(w)) - swap)
            both = rows[(w[:, k] == 1) & (w[:, k + 1] == 1)]
            sign[both, rank[both, k] - 1] += 1
        h = kron(a, eye(5), format="csr")
        for j, s in enumerate(swaps):
            h += kron(diags(G * sign[:, j]), np.eye(5) - s, format="csr")
        yield h


def prepare(data, launch, prices=None):
    """Six calibrated inputs, with one four-delay preparation filter."""
    h = sum(costs(data) if prices is None else prices)
    low, single = eigsh(h, k=6, which="SA", v0=launch[:, 0], tol=1e-11)
    single *= np.sign(launch[:, 0] @ single)
    assert np.linalg.norm(h @ single - single * low) < 1e-9
    step = advance(data)
    live = single.astype(complex)
    bank = live.copy()
    for j in range(1, 4):
        for n in range(4):
            step(live, n)
        bank += np.exp(2j * j) * live
    bank /= 4
    p, b = np.linalg.eigh(bank.conj().T @ bank)
    frame = bank @ ((b / np.sqrt(p)) @ b.conj().T)
    np.testing.assert_allclose(frame.conj().T @ frame, np.eye(6), rtol=0, atol=1e-13)
    return frame, single, low, float(p[0])


def half(n, start, *, return_sweep=False):
    """Isolated determinant with n−4 neutral ranks and the original waits."""
    forms = []
    for colours in combinations(range(n), 3):
        rest = sorted(set(range(n)) - set(colours))
        for low in rest:
            for uppers in combinations([k for k in rest if k != low], (n - 4) // 2):
                forms.append(
                    [
                        1
                        if k in colours
                        else 5
                        if k == low
                        else 4
                        if k in uppers
                        else 0
                        for k in range(n)
                    ]
                )
    w = np.array(sorted(forms))
    stride = 6 ** np.arange(n - 1, -1, -1)
    codes = w @ stride
    cuts = np.cumsum(np.array([0, 1, 1, 1, 0, -3])[w], axis=1)
    q = np.sum(cuts**2, axis=1) / 108
    rows = np.arange(len(w))
    unit = eye(len(w), format="csr")
    u = unit
    static = visited = 0
    for layer in LAYERS:
        h = diags(q)
        gate = diags(np.exp(-1j * q))
        for link in layer:
            k = link - start
            if not 0 <= k < n - 1:
                continue
            a, b, j = e.m.release.block(k, G, w, stride, codes, cuts)
            sign = np.where((w[:, k] == 1) & (w[:, k + 1] == 1), -1, 1)
            s = coo_matrix((sign, (j, rows)), shape=unit.shape)
            h = h + G * (unit - s)
            gate = (diags(a[:, 0]) + s @ diags(b[:, 0])) @ gate
        static = static + h
        visited = visited + u.conj().T @ (h @ u)
        u = gate @ u
    if return_sweep:
        return static, visited, u
    return static, visited


def lowest(h):
    """Calibrate a lower threshold with a full factor, independent of eigensolver convergence."""
    z = eigsh(
        h, k=1, v0=np.ones(h.shape[0]), which="SA", return_eigenvectors=False, tol=1e-9
    )[0]
    a = h.toarray()
    a[np.diag_indices(len(a))] -= z - 0.0001
    factor = np.linalg.cholesky(a)
    assert np.linalg.norm(a - factor @ factor.conj().T, ord=np.inf) < 1e-8
    return float(z)


def joined_certificate(data):
    """Exact lower bound for the static cost of any two determinant teams."""
    w, stride, codes, cuts = data
    rank = np.cumsum(w == 1, axis=1)
    # Price in 1/5400, with g decreased to 157/200. Removing neutral
    # exchanges is a lower bound because they have nonnegative cost.
    diag = 200 * np.sum(cuts**2, axis=1)
    rows, cols = [], []
    for k in range(11):
        both = (w[:, k] == 1) & (w[:, k + 1] == 1)
        diag += 2826 * both * np.where(rank[:, k] == 3, 1, 3)
        i = np.flatnonzero(w[:, k] != w[:, k + 1])
        diag[i] += 4239
        rows.extend(i)
        cols.extend(
            codes.searchsorted(
                codes[i] + (w[i, k + 1] - w[i, k]) * (stride[k] - stride[k + 1])
            )
        )
    h = diags(diag, dtype=float) - 4239 * coo_matrix(
        (np.ones(len(rows)), (rows, cols)), shape=(len(w), len(w))
    )
    x = np.abs(eigsh(h, k=1, v0=np.ones(len(w)), which="SA", tol=1e-10)[1][:, 0])
    for _ in range(80):
        x -= (h @ x) / 250000
    y = np.array([round(t * 1e18) for t in x], dtype=object)
    residual = (diag.astype(object) - 16632) * y
    np.add.at(residual, rows, -4239 * y[cols])
    assert min(y) > 0 and min(residual) > 0 and 16632 == 308 * 54


def calibration():
    tables = []
    for n in range(4, 9):
        prices = []
        for length, first in ((n, 0), (12 - n, n)):
            prices.append([lowest(h) for h in half(length, first)])
        static, visited = np.sum(prices, axis=0)
        # Per side allow the 0.0001 factor shift and a further 0.0001
        # operator error in its calibration, including the factor residual.
        assert static - 0.0004 > 2.74 and visited - 0.0004 > 2.84
        tables.append(
            dict(left=n, per_side=prices, static=float(static), visited=float(visited))
        )
    return tables


def readings(data, launch):
    """Retain the worst 36-probe bank for each test. Check all banks."""
    prices = tuple(costs(data))
    h = sum(prices)
    frame, low, values, success = prepare(data, launch, prices)
    step = advance(data)
    swaps, det = e.projection()
    even = np.eye(5)
    for k in (0, 2, 4):
        even = even @ (np.eye(5) + swaps[k]) / 2
    a, b = np.linalg.eigh(even)
    np.testing.assert_allclose(a, [0, 0, 0, 0, 1], rtol=0, atol=1e-13)
    t = b[:, -1]
    sites = np.where(data[0] == 1)[1].reshape(-1, 6)
    adjacent = (sites[:, 1::2] - sites[:, ::2] == 1).all(axis=1)
    near = sites[:, -1] - sites[:, 0] <= 8

    def tag(v, axis=t):
        return np.einsum("iak,a->ik", v.reshape(-1, 5, 6), axis)

    def gram(v):
        return v.conj().T @ v

    # Countercontrols, including the initial sharp neutral rank order.
    count = low.astype(complex)
    for n in (0, 1):
        step(count, n)
    controls = dict(
        unsmoothed_max_at_two=float(
            np.linalg.eigvalsh(count.conj().T @ (h @ count))[-1]
        ),
        launch_minimum_uniform=float(np.linalg.eigvalsh(launch.T @ (h @ launch))[0]),
        projected_overlap=float(np.linalg.norm(low.T @ launch, ord=2) ** 2),
        original_into_frame=float(
            np.linalg.norm(frame.conj().T @ launch, ord=2) ** 2 / 6
        ),
    )
    initial = tag(frame)
    v = frame.copy()
    worst = {}
    for n in range(81):
        a = tag(v)
        b = tag(v, det)
        assert np.linalg.norm(gram(v) - np.eye(6)) < 1e-11
        if n % 4 == 0:
            visited = 0
        effects = {
            "static": v.conj().T @ (h @ v) / 32,
            "all_even": gram(a),
            "adjacent_even": gram(a[adjacent]),
            "return_after_even": gram(initial.conj().T @ a),
            "return_after_adjacent_even": gram(
                initial[adjacent].conj().T @ a[adjacent]
            ),
            "determinants": gram(b),
            "nine_seats_even": gram(a[near]),
        }
        if n < 80:
            visited = visited + v.conj().T @ (prices[n % 4] @ v)
            if n % 4 == 3:
                effects["visited"] = visited / 32
        for key, op in effects.items():
            upper, bound = LIMITS[key]
            f = measure(op[None])[0]
            rates = np.rint(f * UNIT).astype(np.int64)
            verify(rates, upper, bound)
            value = float(np.linalg.eigvalsh(op)[-1 if upper else 0])
            if (
                key not in worst
                or (value - worst[key]["rate"]) * (1 if upper else -1) > 0
            ):
                worst[key] = dict(
                    rate=value,
                    count=n - 3 if key == "visited" else n,
                    probes=rates.tolist(),
                )
        if n < 80:
            step(v, n)
    return dict(
        low=values.tolist(), filter_minimum=success, controls=controls, worst=worst
    )


UNIT = 10**9
# Direction of inequality (upper?), bound in millionths on probability.
LIMITS = {
    "static": (True, 82500),
    "visited": (True, 87500),
    "all_even": (False, 784000),
    "adjacent_even": (False, 80000),
    "return_after_even": (False, 313000),
    "return_after_adjacent_even": (False, 4900),
    "determinants": (True, 3300),
    "nine_seats_even": (False, 6800),
}


def verify(rates, upper, bound):
    """Exact leading minors on the 12-dimensional real form."""
    assert len(rates) == 36 and np.all((0 <= rates) & (rates <= UNIT))
    real = np.diag(2 * rates[:6])
    imag = np.zeros_like(real)
    for k, (i, j) in enumerate(combinations(range(6), 2)):
        s = rates[i] + rates[j]
        real[i, j] = real[j, i] = 2 * rates[6 + 2 * k] - s
        imag[i, j] = s - 2 * rates[7 + 2 * k]
        imag[j, i] = -imag[i, j]
    a = np.block([[real, -imag], [imag, real]]).astype(object)
    eye12 = np.eye(12, dtype=object)
    tol = UNIT // 10**6
    a = (a - 2 * bound * tol * eye12) * (-1 if upper else 1) - 32 * tol * eye12
    prev = 1
    while len(a):
        pivot = a[0, 0]
        assert pivot > 0
        a = a[1:, 1:] * pivot - a[1:, :1] * a[:1, 1:]
        assert not np.any(a % prev)
        a = a // prev
        prev = pivot


def read(mounted=False):
    chart = e.m.route(12, mounted)
    raw = json.loads(Path(e.__file__).with_suffix(".json").read_bytes())
    assert all(raw[k] == val for k, val in chart.items())
    assert chart["layers"] == list(map(list, LAYERS))
    assert raw["manifest"] == e.m.source(mounted)[0]["manifest_sha256"]
    data, launch = layout()
    joined_certificate(data)
    return dict(
        **chart,
        manifest=raw["manifest"],
        unit=UNIT,
        independent=calibration(),
        **readings(data, launch),
    )


if __name__ == "__main__":
    e.cli(read, __file__)
