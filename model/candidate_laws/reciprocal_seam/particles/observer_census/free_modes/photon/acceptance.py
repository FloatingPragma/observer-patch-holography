"""Null the predicted packet to test all other one-quantum directions on its component."""

import json
from pathlib import Path
from math import log, sqrt
import numpy as np
from scipy.linalg import null_space
from matched import panel, need

HERE = Path(__file__).parent
N = 2**24
SEED = 1557806192
ALPHA = 0.009


def build_settings(W, z, early, labels, K):
    k = np.linalg.eigvalsh(K)
    step = np.exp(-2j * np.arcsin(np.sqrt(k) / 6))
    need(np.linalg.norm(early * step**36 - z) < 1e-11, "Same packet")
    Y = np.vstack((W.conj(), W.conj() * step**36))
    h = Y @ early
    s = np.linalg.norm(Y, axis=1) ** 2
    cost = 4 / 3 * np.exp(s / 2) + np.exp(2 * s) / 6
    settings = []
    rows = []
    for t, offset, ref, others in [
        (13, 0, 75, [i for i in labels if i != 75]),
        (49, 100, 141, [146, 69, 142]),
    ]:
        j = offset + labels.index(ref)
        need(np.argmax(abs(h[offset : offset + 100])) + offset == j, "Reference")
        for face in others:
            i = offset + labels.index(face)
            row = np.zeros(200, complex)
            row[i] = 1
            row[j] = -h[i] / h[j]
            row /= abs(row) @ cost
            rows.append(row)
            settings.append([t, face, ref])
    return Y, np.array(rows), settings, step


def outcome():
    setup, W, z, early, labels, _, K, _, _ = panel()
    old = json.loads((HERE / "matched.json").read_text())
    need(
        json.loads(json.dumps(setup)) == old["calibration"] and labels == old["faces"],
        "Calibration",
    )
    Y, M, settings, step = build_settings(W, z, early, labels, K)
    m = np.vdot(early, early).real
    f = early / sqrt(m)
    D = M @ Y
    _, sv, Vh = np.linalg.svd(D, full_matrices=True)
    need(
        len(sv) == 102 and sv[-1] > 0.038 and np.linalg.norm(D @ f) < 1e-10,
        "Sensitivity",
    )
    blind = null_space(np.vstack((D[:99], f.conj())))
    need(
        blind.shape == (103, 3) and np.linalg.norm(D[:99] @ blind) < 1e-12, "Early null"
    )
    _, late, Vlate = np.linalg.svd(D[99:] @ blind)
    missed = blind @ Vlate[-1].conj()
    weakest = Vh[-2].conj()
    G = Y @ Y.conj().T
    # Entrywise powers sum the Gram of symmetric tensor powers.
    remainder = 16 / 9 * np.sinh(G) - 4 / 9 * np.sinh(2 * G) + np.sinh(4 * G) / 36 - G
    tail = np.linalg.eigvalsh(M @ remainder @ M.conj().T)[-1]
    need(tail < 2e-7, "Tail")

    def arms(y):
        h = Y @ y
        return (4 / 3 * np.sinh(h) - np.sinh(2 * h) / 6) / sqrt(np.sinh(m))

    def single(x):
        return abs(D @ x) ** 2

    rates = dict(
        selected=abs(M @ arms(early)) ** 2,
        single=single(f),
        weakest=single(weakest),
        missed=single(missed),
        one_step_late=abs(M @ arms(early * step)) ** 2,
        rim_marked=abs(M) ** 2 @ abs(arms(early)) ** 2,
    )
    rng = np.random.default_rng(SEED)
    counts = {name: rng.binomial(N, p) for name, p in rates.items()}
    need(
        counts["selected"].sum()
        == counts["single"].sum()
        == counts["missed"][:99].sum()
        == 0,
        "Check design for nonzero counts",
    )
    need(
        all(
            counts[key].sum() > 0
            for key in ("weakest", "missed", "one_step_late", "rim_marked")
        ),
        "Missing control",
    )
    upper = -log(ALPHA) / N
    orth = ((sqrt(upper) + sqrt(2e-7) + 1e-10) / 0.038) ** 2
    prior = old["any_one_lower"]
    need(ALPHA + 0.01 / 14 < 0.01 and prior > 0.9112, "Joint confidence")
    return dict(
        calibration=setup,
        seed=SEED,
        trials_per_setting=N,
        settings=settings,
        amplitudes=[float(sv[-1]), float(sv[0])],
        late_min=float(late[-1]),
        tail_squared=float(tail),
        counts={key: x.tolist() for key, x in counts.items()},
        totals={key: int(x.sum()) for key, x in counts.items()},
        predicted_sums={key: float(y.sum()) for key, y in rates.items()},
        sum_upper=upper,
        orthogonal_one_upper=orth,
        target_one_lower=0.9112 - orth,
    )


if __name__ == "__main__":
    import sys

    p = HERE / "acceptance.json"
    result = outcome()
    if "--write" in sys.argv:
        p.write_text(json.dumps(result, indent=2) + "\n")
    else:
        receipt = json.loads(p.read_text())
        for name in ("amplitudes", "late_min", "tail_squared"):
            need(
                np.allclose(receipt.pop(name), result.pop(name), atol=1e-12, rtol=0),
                name,
            )
        for key, x in result.pop("predicted_sums").items():
            need(abs(receipt["predicted_sums"][key] - x) < 1e-12, key)
        del receipt["predicted_sums"]
        need(json.loads(json.dumps(result)) == receipt, "Receipt")
