"""Local electric comparisons on unselected ordinary strict openings."""

from itertools import product
import json
from pathlib import Path
import sys
import networkx as nx
import numpy as np

from ....electric import repair_terms
from ...row_13.field_tags import study as tags
from ...row_13.radiation_exchange import spectrum
from ..local_flight import local
from ..charge_release.listen import frequencies
from ..local_copies.read import meter_pair

HERE = Path(__file__).resolve().parent
SLOTS = np.sort(np.r_[local.SLOTS, 376])
AGES = (0, 1, 13, 37, 150, 1024, 262144)
EPS = 1e-11
UNIT = 10**12


def openings(g):
    # Every stock outside the doubles and six colours starts vacant.
    start = np.zeros(80, dtype=int)
    start[list(tags.TIPS)] = 1
    start[[32, 17]] = 6

    def ready(x):
        return {tuple(sorted((i, j))) for i, j in g.edges if {x[i], x[j]} == {0, 6}}

    assert ready(start) == set(tags.BIRTH)
    for first, last in (tags.BIRTH, tags.BIRTH[::-1]):
        weights = {}
        for a, b in product(repair_terms(6, 0), repeat=2):
            x = start.copy()
            x[list(first)] = a.left, a.right
            assert ready(x) == {last}
            x[list(last)] = b.left, b.right
            assert not ready(x)
            key = tuple(int(x[k]) for k in [32, 17])
            weights[key] = weights.get(key, 0) + float(a.amplitude * b.amplitude) ** 2
        assert len(weights) == 4 and set(weights.values()) == {0.25}
    return len(weights)


def native(f, source, receiver, waits):
    # Unsorted first moment. One half of the ordinary writes move.
    E = np.zeros(len(f.edges))
    E[source] = 1.5
    phi = np.zeros(len(f.area))
    curve = []
    for _ in range(max(waits) + max(SLOTS) + 1):
        curve.append(E[receiver])
        phi -= f.c.T @ E / 3
        E += f.c @ (phi / f.area) / 3
    return np.array([np.asarray(curve)[n + SLOTS] for n in waits])


def design(A):
    # Only the vacuum second moments are needed in this inverse.
    G = (A @ A.conj().T).real
    inv = np.linalg.inv(G + 1)
    w = inv.sum(axis=1)
    P = inv - np.outer(w, w)
    assert abs(w.sum() - 1) < 1e-10 and abs(w @ A).max() < 1e-10
    return G, w, P


def score(P, w, target, M):
    # Compare ALL outcomes against their common relation to the
    # steady reading. The reference target has its steady part removed.
    L = np.eye(len(w)) - np.outer(target, w)
    W = L.T @ P @ L
    number = (np.sum(W * M) - 52) / 4
    return number, abs(W).sum()


def observe(A, steady, amplitude):
    # Reconstruct the raw symmetric products on the two-meter bank.
    # At most two readings per trial, first readings for diagonals.
    K = A @ A.conj().T
    i, j = np.triu_indices(len(A), 1)
    M = np.zeros(K.shape)
    h = steady + 2 * (A @ amplitude).real
    for m in [np.zeros(len(A)), h]:
        singles = np.arange(len(A))
        diagonal = meter_pair(K, m, singles, singles)
        M[singles, singles] += (diagonal[2] - 1 + m * m) / 2
        M[i, j] += meter_pair(K, m, i, j)[4] / 2
    M[j, i] = M[i, j]
    return M.round(12)


def rd(x):
    return round(float(x), 11)


def single(f, j, alpha, step, waits):
    w = -np.angle(f.phase)
    lines = np.r_[frequencies(w), w, -w]
    assert len(lines) == 1405 and np.diff(np.sort(lines)).min() > 1.5e-5
    rng = np.random.default_rng(2026121204)
    t = np.sort(rng.choice(np.arange(1, 262145), size=3000, replace=False))
    field = f.field[j]
    V = field * np.exp(-1j * np.outer(t, w))
    Q = np.exp(-1j * np.outer(lines, t))
    # First column extracts time-average square. Others extract the
    # weighted displacement test from the raw unconditioned squares.
    target = np.zeros((len(lines), len(waits) + 1), complex)
    target[0, 0] = 1
    target[0, 1:] = 0.5
    packets = alpha * np.exp(-1j * np.outer(waits, w))
    target[-52:-26, 1:] = (-field * packets.conj() / (2 * step)).T
    target[-26:, 1:] = target[-52:-26, 1:].conj()
    weights = (Q.conj().T @ np.linalg.solve(Q @ Q.conj().T, target)).real
    assert abs(Q @ weights - target).max() < 1e-12
    cap = abs(weights).sum(axis=0).max()
    assert cap < 15 and min(field**2) > 0.00098
    vacuum = field @ field
    constant = (np.linalg.norm(field * alpha) ** 2 - vacuum - step**2 / 2) / 2
    outputs = []
    for k, (n, z) in enumerate(zip(waits, packets, strict=True)):

        def measure(x):
            h = step + 2 * (V @ x).real
            raw = np.round(vacuum + h * h / 2, 12)
            assert raw @ weights[:, 0] < 6.9
            value = raw @ weights[:, k + 1] + constant
            expect = np.linalg.norm(field * (z - x)) ** 2 / 2
            assert abs(value - expect) < 1e-9
            return rd(value)

        outputs.append(
            [
                n,
                measure(z),
                measure(0 * z),
                measure(z * f.phase),
                measure(z / np.sqrt(2)),
            ]
        )
    assert max(abs(x[1]) for x in outputs) < 1e-9
    assert min(min(x[2:]) for x in outputs) > 1e-6
    return dict(
        count=len(t),
        first=int(t.min()),
        last=int(t.max()),
        seed=2026121204,
        dual_cap=15,
        weight_floor=0.00098,
        harmonic_error=1e-11,
        number_upper=5.1e-6,
        rows=outputs,
    )


def run(mounted=False):
    src = local.src
    chart, c, a, D, _, sha = src.chart(1, mounted)
    prev = tags.HERE / "result.json"
    old = json.loads(prev.read_bytes())
    assert sha == old["archive_sha256"] and old["manifest_sha256"] == src.PINS[0]
    assert tags.BIRTH == ((32, 70), (17, 19))
    g = nx.Graph(chart.seams)
    branches = openings(g)
    f = local.Field(c.toarray(), a, chart.seams, 1)
    x, y = [chart.seams.index(k) for k in tags.BIRTH]
    j = chart.seams.index(local.PAIR)
    assert c.getrow(y).nnz == 0 and c.getrow(x).nnz > 0 and c.getrow(j).nnz > 0
    poly, check = spectrum.polynomial(mounted)
    assert check == sha and spectrum.certify(poly) == [[2, 25, 25], [52]]
    D = D.toarray()
    gradient = D.T @ np.linalg.pinv(D @ D.T) @ D
    assert abs(gradient[j, y]) < 1e-12
    step = 3 * gradient[j, x]
    alpha = f.write[:, x] * 3
    power = np.vdot(alpha, alpha).real
    A = f.field[j] * f.phase[None, :] ** SLOTS[:, None]
    G, w, P = design(A)
    waits = sorted({n + s for n in AGES for s in range(2)})
    means = native(f, x, j, waits)
    assert abs(means @ w - step / 2).max() < 1e-10
    # A single locally measured pilot predicts all further templates.
    trace = means[0] * 2
    reference = [
        np.real((A * f.phase[None, :] ** n) @ A.conj().T) @ P @ trace for n in waits
    ]
    p = power * np.exp(-power) / 2
    overlap = np.exp(-(np.linalg.norm((f.phase - 1) * alpha) ** 2) / 2)
    records = []
    closest = []
    for n, h, q in zip(waits, means, reference, strict=True):
        z = alpha * np.exp(1j * n * np.angle(f.phase))
        np.testing.assert_allclose(q + step, h * 2, atol=1e-9, rtol=0)
        assert abs(q @ P @ q / 4 - power) < 1e-10
        M = observe(A, step, z)
        np.testing.assert_allclose(M, G + 2 * np.outer(h, h), atol=1e-9, rtol=0)
        residual, norm = score(P, w, q / step, M)
        assert abs(residual) < 1e-9 and norm < 30000

        # Alternative comparisons under the same blank and calibration.
        def alternative(beta):
            H = step + 2 * (A @ beta).real
            result = score(P, w, q / step, G + np.outer(H, H) / 2)[0]
            assert abs(result - np.linalg.norm(z - beta) ** 2 / 2) < 1e-9
            return rd(max(result, 0))

        closest.append(alternative((1 + f.phase) * z / 2))
        records.append(
            dict(
                n=n,
                mean=[round(float(v) * UNIT) for v in h],
                weight_sum=rd(norm),
                residual=rd(residual),
                stopped=alternative(alpha),
                one_late=alternative(f.phase * z),
                static=alternative(0 * z),
                half_power=alternative(z / np.sqrt(2)),
                reverse=alternative(alpha * f.phase.conj() ** n),
            )
        )
    # Same vacuum and spectrum, same first two field reports, but a
    # rotation that reflects the next signal's independent direction.
    basis = np.column_stack([alpha, f.phase * alpha])
    v = f.phase**2 * alpha
    v -= basis @ np.linalg.lstsq(basis, v, rcond=None)[0]
    v /= np.linalg.norm(v)
    H = np.eye(26) - 2 * np.outer(v, v.conj())
    R = H @ np.diag(f.phase) @ H

    def missed(n):
        z = np.linalg.matrix_power(R, n) @ alpha
        h = step + 2 * (A @ z).real
        r = score(P, w, reference[waits.index(n)] / step, G + np.outer(h, h) / 2)[0]
        return rd(max(r, 0))

    control = [missed(t) for t in [0, 1, 2, 13]]
    assert max(control[:2]) < 1e-8 and min(control[2:]) > 1e-7
    eps = 8e-8
    margin = (1 - overlap) * (1 - np.sqrt(1 - overlap**2) - 2 * np.sqrt(2 * eps)) / 4
    assert min(closest) > margin
    bare = single(f, j, alpha, step, waits)
    loose = bare["number_upper"]
    loose_margin = (
        (1 - overlap) * (1 - np.sqrt(1 - overlap**2) - 2 * np.sqrt(2 * loose)) / 4
    )
    return dict(
        single=bare,
        single_relay_lower=rd(loose_margin - 1e-9),
        fixed_replacement=min(closest),
        release=src.native.RELEASE,
        manifest_sha256=src.PINS[0],
        archive_sha256=sha,
        prior_sha256=src.digest(prev),
        design_sha256=src.digest(HERE / "DESIGN.md"),
        receiver=list(local.PAIR),
        birth=[list(z) for z in tags.BIRTH],
        outcomes=branches,
        unit=UNIT,
        slots=SLOTS.tolist(),
        static_difference=rd(step),
        moved_power=rd(power),
        one=rd(p),
        overlap=rd(overlap),
        moment_error=EPS,
        residual_upper=eps,
        relay_lower=rd(margin - 1e-9),
        one_lower=rd(p - np.sqrt(eps) - 1e-10),
        one_upper=rd(p + np.sqrt(eps) + 1e-10),
        hidden_rotation=control,
        records=records,
    )


if __name__ == "__main__":
    result = run("--archive" in sys.argv)
    file = HERE / "result.json"
    if "--write" in sys.argv:
        file.write_text(json.dumps(result, indent=2) + "\n")
    assert json.loads(file.read_bytes()) == result
    print(
        result["one"],
        result["residual_upper"],
        result["relay_lower"],
        result["hidden_rotation"],
    )
