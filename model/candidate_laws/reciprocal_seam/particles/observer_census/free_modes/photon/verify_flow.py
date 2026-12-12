"""Check the counter law by coherent overlaps and the bridge by a regional ledger."""

import json
from pathlib import Path
import numpy as np
from scipy.linalg import sqrtm
from delay_pair import camera, need


def read(name):
    return json.loads(Path(__file__).with_name(name + ".json").read_text())


def close(a, b):
    need(np.max(abs(np.asarray(a) - b)) < 1e-8, "Mismatch")


r = read("flow")
old = read("same_lines")
t = read("timing")
chart, edges, _, source, _, C, _, _, _ = camera()
need(chart["manifest_sha256"] == r["manifest"] == old["manifest"], "Manifest")
ids = old["faces"]
C = C[:, ids].astype(float)
K = C.T @ C
nu = sqrtm(K - K @ K / 36).real
W = sqrtm(np.linalg.solve(36 * nu, K)).real
U = np.eye(len(K)) - K / 18 - 1j * nu / 3
z = 3 * W[ids.index(source)]
g = 3 * W @ (np.array(old["weights"]) @ np.array([1, 1j]))
c = np.array(t["coefficients"]) @ np.array([1, 1j])
Z = [z]
L = np.linalg.matrix_power(U, t["spacing"])
for _ in c[1:]:
    Z.append(L @ Z[-1])
Z = np.array(Z)
close(Z.T @ c, g)


def odd(A, d):
    H = A.conj() @ A.T
    return np.vdot(d, (np.exp(H) - np.exp(-H)) @ d).real / 2


D = odd(Z, c)
close(1 / D, t["single"])
N = r["trials"]
rng = np.random.default_rng(r["seed"])


def limits(k):
    from scipy.special import bdtri

    eps = 0.01 / 96
    return np.array(
        [bdtri(k - 1, N, 1 - eps) if k else 0, bdtri(k, N, eps) if k < N else 1]
    )


def check(w, A, d, norm, bank):
    size = np.vdot(w, w).real
    u = (A @ w / np.sqrt(size))[:, None]
    single = 2 * odd(u / np.sqrt(2), d) / norm
    both = odd(u, d) / norm - single
    close([single, both], [bank["single"], bank["double"]])
    s, b, _ = rng.multinomial(N, [single, both, 1 - single - both])
    need((s, b) == (bank["one_output"], bank["both_outputs"]), "Counts")
    lo, hi = limits(s)
    close(size * np.array([max(0, lo - limits(b)[1]), hi]), bank["bounds"])
    close(abs(d @ (A @ w)) ** 2 / norm, bank["one_weighted"])


X = 3 * (nu - 1j * K / 6) @ np.linalg.inv(sqrtm(K @ nu).real)
B = -18j * W
for step in range(25):
    B1 = B - K @ X / 3
    X1 = X + B1 / 3
    B2 = B1 - K @ X1 / 3
    for row in r["reports"]:
        if row["comparison"] != step:
            continue
        i, j = map(ids.index, row["faces"])
        (e,) = np.flatnonzero(C[:, i] * C[:, j])
        need(list(edges[e]) == row["stations"], "Address")
        links = abs(C).T @ abs(C)
        links[i, j] = links[j, i] = 0
        F = {j}
        while True:
            more = set(np.where(links[list(F)].any(axis=0))[0]) - F
            if not more:
                break
            F.update(more)
        need(len(F) == row["far_size"], "Reach")
        F = sorted(F)
        x = C[e, i] * C[e] @ ((X + X1) / 2)
        for name, A, d, norm, v in [
            ("home", z[None, :], np.ones(1), np.sinh(z @ z), z),
            ("timed", Z, c, D, g),
        ]:
            q = v / np.sqrt(norm)

            def delta(faces, seams):
                def energy(P, H, J):
                    return (
                        np.linalg.norm(C[seams] @ (P @ q)) ** 2
                        + np.vdot(H[faces] @ q, J[faces] @ q).real
                    )

                return energy(X1, B1, B2) - energy(X, B, B1)

            close(delta(slice(None), slice(None)), 0)
            for k, record in enumerate(row[name]):
                y = [B1[i], -C[e, i] * C[e, j] * B1[j]][k]
                check(x + y, A, d, norm, record["plus"])
                check(x - y, A, d, norm, record["minus"])
                J = 2 * np.real((x @ q).conj() * (y @ q)) / 3
                close(J, record["flow"])
                close(
                    [
                        record["plus"]["bounds"][u] / 6
                        - record["minus"]["bounds"][1 - u] / 6
                        for u in (0, 1)
                    ],
                    record["bounds"],
                )
                need(np.prod(record["bounds"]) > 0, "Sign")
                xr = C[e, j] * C[e] @ ((X + X1) / 2)
                yr = [B1[j], -C[e, i] * C[e, j] * B1[i]][1 - k]
                close(2 * np.real((xr @ q).conj() * (yr @ q)) / 3, -J)
                if i not in F:
                    seams = C[:, F].any(axis=1)
                    seams[e] = k == 0
                    close(delta(F, seams), J)
        print(row["faces"], step, "checked")
    X, B = X1, B1

# Calibration of the single-update obstruction, two adjacent comparisons.
i, j = map(ids.index, [143, 140])
(e,) = np.flatnonzero(C[:, i] * C[:, j])
s = C[e, i] * C[e, j]


def forms(P, H):
    H1 = H - K @ P / 3
    x = P[i] + s * P[j] + (H1[i] + s * H1[j]) / 6
    return np.array(
        [
            (np.outer(x.conj(), y) + np.outer(y.conj(), x)) / 3
            for y in (H1[i], -s * H1[j])
        ]
    )


one = forms(X, B)
two = one + forms(X @ U, B @ U)
need(
    np.max(abs(np.linalg.eigvalsh(one)[:, -2])) < 1e-10
    and np.min(np.linalg.eigvalsh(two)[:, -2]) > 0.021,
    "Time control",
)

# Exploratory windows for the actual pair, from the last appointment.
P = np.column_stack([z / np.linalg.norm(z), g])
T = U.conj().T
H = np.linalg.matrix_power(T, 25) @ P
series = []
for _ in range(65):
    series.append(H.conj().T @ one @ H)
    H = U @ H
series = np.array(series)
for start, width_expected in [(0, 33), (13, 49), (None, 33)]:
    for width in range(1, 66):
        choices = range(66 - width) if start is None else [start]
        vals = [
            (np.linalg.eigvalsh(series[a : a + width].sum(axis=0)).min(), a)
            for a in choices
            if a + width <= 65
        ]
        if vals and max(vals)[0] > 1e-7:
            need(width == width_expected, "Scan")
            print("window", start, width, max(vals))
            break
    else:
        raise ValueError("No window")

# Rebuild regional storage in the two packet basis at both endpoints.
close(P.conj().T @ P, np.eye(2))
links = abs(C).T @ abs(C)
links[i, j] = links[j, i] = 0
from scipy.sparse.csgraph import connected_components

_, labels = connected_components(links, directed=False)
far = labels == labels[j]
need(far.sum() == 59, "Cut")


def ledger(t):
    H = np.linalg.matrix_power(U, t - 25) @ P
    A = C @ X @ H
    M = (B @ H)[far].conj().T @ ((B - K @ X / 3) @ H)[far]
    for include in [True, False]:
        mask = C[:, far].any(axis=1)
        mask[e] = include
        yield A[mask].conj().T @ A[mask] + (M + M.conj().T) / 2


for a, b in [(0, 33), (13, 62)]:
    J = series[a:b].sum(axis=0)
    close(J, np.array(list(ledger(b))) - np.array(list(ledger(a))))
    print(a, b, np.linalg.eigvalsh(J), J)
