"""Reconstruct the two-copy signs from local electric moments and source tomography."""

from itertools import product
from pathlib import Path
import argparse
import json
import numpy as np

from ..local_flight import local as loc
from ..selection_free import compare as earlier

HERE = Path(__file__).resolve().parent
WORDS = np.array(list(product((0, 1), repeat=3)))
X = np.array([[0, 1], [1, 0]])
Y = np.array([[0, -1j], [1j, 0]])
Z = np.diag([1, -1])
EPS = 1e-12


def traces(f, edges, receiver, waits):
    # Three basis responses in native edge order, before any modal projection.
    drive = np.zeros((len(f.edges), 3))
    drive[edges] = 3 * np.eye(3)
    phi = -f.c.T @ drive / 3
    E = f.c @ (phi / f.area[:, None]) / 3
    h = []
    for _ in range(max(waits) + int(loc.SLOTS[-1]) + 1):
        h.append(E[receiver].copy())
        phi -= f.c.T @ E / 3
        E += f.c @ (phi / f.area[:, None]) / 3
    return [WORDS @ np.array(h)[n + loc.SLOTS].T for n in waits]


def tomography(d, angles):
    # Source-only reports. Retain all 63 nonidentity signs.
    H = d @ d.conj().T
    r = np.diag(H).real / 2
    rho = (
        np.exp(H - r[:, None] - r[None, :] + 1j * (angles[:, None] - angles[None, :]))
        / 8
    )
    axes = [np.eye(2), X, Y, Z]
    raw = []
    for a, b, c in product(axes, repeat=3):
        raw.append(round(np.trace(rho @ np.kron(a, np.kron(b, c))).real, 13))
    return raw


def pointer(raw):
    axes = [np.eye(2), X, Y, Z]
    return (
        sum(
            v * np.kron(a, np.kron(b, c))
            for (a, b, c), v in zip(product(axes, repeat=3), raw, strict=True)
        )
        / 8
    )


def score(A, B, H, S, T):
    # A, B are the within-age complex Grams, H the cross-age Gram.
    U = S * np.exp(-A.T)
    V = T * np.exp(-B.T)
    h = H.diagonal()
    p = U.diagonal() @ A.diagonal()
    joint = np.sum(U * V.T * np.outer(h.conj(), h))
    field = U.diagonal() @ abs(H) ** 2 @ V.diagonal()
    assert max(abs(x.imag) for x in [p, joint, field]) < 1e-11
    return [round(float(x.real), 12) for x in [p, joint, field]]


def certify(G, measured):
    # This fixed budget applies to rounded reports with zero residual.
    if np.max(abs(measured - G)) > 1e-14:
        raise ValueError("resolve the displaced occupation before inferring copy signs")


def decode(G, J, means, raw, covariance):
    certify(G, covariance)
    # Only local moments enter. No transfer clock, source edges or saved waveform.
    S = pointer(raw)
    inv = np.linalg.inv(G)
    L = [h @ inv / 2 for h in means]
    assert max(abs(x).sum(axis=1).max() for x in L) < 40
    assert abs(inv).sum() < 19000 and np.linalg.norm(inv, 2) < 450
    assert abs(S).max() < 0.13

    def gram(x, y):
        return x @ (G + 1j * J) @ y.T

    A = gram(L[0], L[0])
    out = []
    for x in L:
        B = gram(x, x)
        assert B.diagonal().real.max() < 0.05

        def matched(s):
            return score(B, B, B, s, s)

        out.append(
            dict(
                matched=matched(S),
                crossed=score(A, B, gram(L[0], x), S, S),
                marked=matched(np.diag(S.diagonal())),
            )
        )
    return out


def meter_pair(vacuum, mean, s, t):
    # Gaussian unit-gain meters [Q,P]=i. Both Q variances 1, P variances 1/4.
    # The kick on the later meter depends on the first P but does not
    # bias the real cross moment. Single-time variances use the first meter.
    a, b = mean[s], mean[t]
    return [
        a,
        b,
        vacuum[s, s].real + 1,
        vacuum[t, t].real + 1 + vacuum[t, s].imag ** 2,
        (vacuum[s, t] - 1j * vacuum[s, t].imag).real + a * b,
    ]


def run(mounted=False):
    src = loc.src
    src.check_operations()
    t, c, a, D, strict, sha = src.chart(1, mounted)
    f = loc.Field(c.toarray(), a, t.seams, 1)
    prior = earlier.HERE / "result.json"
    old = json.loads(prior.read_bytes())
    assert old["archive_sha256"] == sha and old["manifest_sha256"] == src.PINS[0]
    assert sorted(strict) == [tuple(x) for x in old["contacts"]] and set(
        strict.values()
    ) == {1}
    edges = [t.seams.index(k) for k in sorted(strict)]
    receiver = t.seams.index(loc.PAIR)
    waits = (*earlier.WAITS, earlier.WAITS[-1] + 1)
    means = [h.round(13) for h in traces(f, edges, receiver, waits)]
    d = 3 * (WORDS @ f.write[:, edges].T) * (f.phase - 1)
    # Use a definite stationary gradient for the source tomography.
    q = np.zeros(len(t.owners))
    q[[i for i, _ in sorted(strict)]] = -3
    guards = sorted(set(t.owners) - set(sum((list(k) for k in strict), [])))[:9]
    q[guards] = 1
    e = np.linalg.lstsq(D.toarray(), q, rcond=None)[0]
    assert np.max(abs(c.T @ e)) < 1e-12
    raw = tomography(d, -WORDS @ (9 + 6 * e[edges]) / 108)
    # Only the later meter's variance needs a disturbance correction.
    V = f.phase[None, :] ** loc.SLOTS[:, None] * f.field[receiver]
    vacuum = V @ V.conj().T
    s, t = np.triu_indices(len(loc.SLOTS), 1)

    def recover(h):
        first = meter_pair(vacuum, h, np.arange(len(h)), np.arange(len(h)))
        measured = np.diag(first[2] - 1)
        probe = meter_pair(vacuum, h, s, t)
        measured[s, t] = measured[t, s] = probe[-1] - probe[0] * probe[1]
        return measured

    G = recover(np.zeros(len(loc.SLOTS))).round(13)
    kick_shift = 2 * vacuum[t, s].imag
    J = np.zeros_like(G)
    J[t, s] = (kick_shift / 2).round(13)
    J[s, t] = -J[t, s]
    assert abs(vacuum - (G + 1j * J)).max() < EPS
    # Keep every branch and compress only after checking the whole bank.
    for histories in means:
        for h in histories:
            covariance = G + (recover(h) - G).round(12)
            certify(G, covariance)
    rows = decode(G, J, means, raw, covariance)
    for n, h, row in zip(waits, means, rows, strict=True):
        row["n"] = n
        native = 2 * (V @ (d * np.exp(1j * np.angle(f.phase) * n)).T).real.T
        assert abs(native - h).max() < 1e-9
        if n in earlier.WAITS:
            before = old["records"][earlier.WAITS.index(n)]
            np.testing.assert_allclose(
                row["matched"], [before["one"], *before["matched"]], rtol=0, atol=1e-11
            )
            np.testing.assert_allclose(
                row["crossed"][1:],
                [before["joint"], before["field"]],
                rtol=0,
                atol=1e-11,
            )
            assert abs(row["marked"][1] - old["marked"]["joint"]) < 1e-11
    # An extra photon outside every illuminated direction at release.
    _, _, Q = np.linalg.svd(d, full_matrices=True)
    u = Q[-1]
    assert abs(d.conj() @ u).max() < 1e-12
    v = V @ u
    excess = 2 * np.outer(v, v.conj()).real
    hidden = np.trace(np.linalg.solve(G, excess)) / 4
    assert abs(hidden - 1) < 1e-9
    missing = np.linalg.matrix_rank(np.delete(G, 0, axis=0))
    assert missing == 51
    # Numeric budget from README, including the conversion to true
    # displacements of measured coefficients and their unknown Gram.
    residual = (2 * EPS + (81 * EPS) ** 2) * 19001 / 4
    assert residual < 1e-8
    dx = 1e-8 + 2 * np.sqrt(1e-8 * 0.051) + np.sqrt(8) * 0.051 / 0.90 * (2e-4 + 8e-6)
    assert dx + 1e-8 < 8e-5
    assert (2 * 0.02054 + dx) * dx + 1e-8 < 3.4e-6
    assert rows[0]["matched"][1] - rows[1]["crossed"][1] > 2 * 3.4e-6
    ideal = rows[0]["matched"]
    # Signed pilot means at a fixed local slot distinguish a sign reversal
    # even though all copy-purity scores ignore a common signal reversal.
    i, j = np.unravel_index(abs(means[0]).argmax(), means[0].shape)
    direction = dict(
        word=WORDS[i].tolist(),
        slot=int(loc.SLOTS[j]),
        electric=[float(h[i, j]) for h in means],
    )
    assert abs(direction["electric"][0]) > 0.01
    probe = meter_pair(vacuum, means[0][i], 0, 1)

    return dict(
        release=src.native.RELEASE,
        manifest_sha256=src.PINS[0],
        archive_sha256=sha,
        design_sha256=src.digest(HERE / "DESIGN.md"),
        previous_sha256=src.digest(prior),
        receiver=list(loc.PAIR),
        guards=guards,
        slots=loc.SLOTS.tolist(),
        source=raw,
        calibration=dict(
            minimum_eigenvalue=round(float(np.linalg.eigvalsh(G)[0]), 9),
            inverse_abs_sum=round(float(abs(np.linalg.inv(G)).sum()), 5),
            moment_error=EPS,
            pointer_error=1e-6,
        ),
        direction=direction,
        first_pair=[round(float(x), 12) for x in probe],
        limits=dict(
            displaced_number=1e-8,
            one_error=8e-5,
            score_error=3.4e-6,
            matched_purity_lower=round(
                (ideal[1] - 3.4e-6) / (ideal[0] + 8e-5) ** 2 - 1e-7, 8
            ),
            matched_entanglement_lower=round(ideal[1] - ideal[2] - 6.8e-6 - 1e-9, 10),
            stop_gap_lower=round(ideal[1] - rows[1]["crossed"][1] - 6.8e-6 - 1e-9, 10),
        ),
        excess_covariance=float(abs(covariance - G).max()),
        hidden_excess=round(float(hidden), 9),
        records=rows,
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("--archive", action="store_true")
    cli.add_argument("--write", action="store_true")
    args = cli.parse_args()
    ans = run(args.archive)
    path = HERE / "result.json"
    if args.write:
        path.write_text(json.dumps(ans, indent=2) + "\n")
    assert ans == json.loads(path.read_bytes())
    print("Local moment reconstruction checked.")
