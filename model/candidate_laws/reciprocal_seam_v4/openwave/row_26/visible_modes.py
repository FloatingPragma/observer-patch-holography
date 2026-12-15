"""Test completeness of a wave survey from two records on the nine singlet holders."""

import json
from pathlib import Path

import numpy as np

from . import nested_screen as n

OUT = Path(__file__).with_suffix(".json")


def prepare():
    w, words, *_ = n.basis()
    power = 3 ** np.arange(8, -1, -1)
    rows = []
    for edge in n.VISITS:
        i, j = map(n.LABELS.index, edge)
        r = words.copy()
        r[:, [i, j]] = r[:, [j, i]]
        rows.append(np.searchsorted(words @ power, r @ power))
    return w, (3 * (words.T == 2) - 1)[:, :, None], rows


def play(data, rows, sign=1):
    for r in rows if sign == 1 else rows[::-1]:
        data = data + 1j * sign * data[..., r, :]
    return data / 16


def integer_step(pair, rows, sign):
    real, imag = pair
    for r in rows if sign == 1 else rows[::-1]:
        real, imag = real - sign * imag[..., r, :], imag + sign * real[..., r, :]
    return real, imag


def volume_minor(w, flags, rows):
    # Evaluate the first eight flags and their time-symmetric first returns on
    # the common support. All entries are real integers after clearing 2*16².
    q = flags[:8]
    start = (w, np.zeros_like(w))
    real = np.zeros(q.shape[:-1] + (w.shape[-1],), dtype=np.int64)
    imag = real.copy()
    for sign in (-1, 1):
        f, g = integer_step(start, rows, sign)
        a, b = integer_step((q * f, q * g), rows, -sign)
        real += a
        imag += b
    blank = q * w
    vectors = np.column_stack(
        (
            np.vstack((blank, real)).reshape(16, -1),
            np.vstack((np.zeros_like(blank), imag)).reshape(16, -1),
        )
    )
    # The integer Gram fits in int64. Its determinant is needed only modulo 101.
    assert vectors.shape[1] * int(np.abs(vectors).max()) ** 2 < 2**62
    gram = vectors @ vectors.T
    mod = 101
    a = gram % mod
    det = 1
    for j in range(16):
        pivot = next(k for k in range(j, 16) if a[k, j])
        if pivot != j:
            a[[j, pivot]] = a[[pivot, j]]
            det = -det
        det = det * int(a[j, j]) % mod
        a[j] = a[j] * pow(int(a[j, j]), -1, mod) % mod
        a[j + 1 :] = (a[j + 1 :] - a[j + 1 :, j, None] * a[j]) % mod
    assert det != 0
    return gram, det


def records():
    w, flags, rows = prepare()
    gram, det = volume_minor(w, flags, rows)
    frame = np.linalg.qr(w)[0]
    basis = frame.T @ w
    sweep = frame.T @ play(frame, rows)
    f, _, d = n.preparation()
    initial = np.array(f[0] / d, complex) + 1j * np.array(f[1] / d, complex)
    sources = [basis @ initial @ np.linalg.inv(basis)]
    for k in (1, 3):
        m = np.linalg.matrix_power(sweep, k)
        x = (m + m.conj().T) / 2
        sources.append(x - x.trace() * np.eye(42) / 42)
    first = flags * frame
    out = []
    for stop in range(3):
        values = []
        for src in sources:
            last = (flags * (frame @ src)).reshape(9, -1)
            values.append((first.reshape(9, -1).conj() @ last.T).real / 84)
        out.append(values)
        if stop < 2:
            first, frame = play(first, rows), play(frame, rows)
    return np.array(out), gram, det


def report():
    raw, gram, det = records()
    g = raw[0, 0, :8, :8]
    assert np.max(abs(raw[0, 1:])) < 1e-12
    L = np.linalg.inv(np.linalg.cholesky(g))
    cov = np.array([[L @ ((m + m.T) / 2)[:8, :8] @ L.T for m in row] for row in raw])
    defect = cov[2, 0] - 2 * cov[1, 0] @ cov[1, 0] + np.eye(8)
    assert np.linalg.eigvalsh(defect)[0] > 0.12

    def rounded(x):
        return np.round(x, 10).tolist()

    reference = json.loads(n.OUT.read_bytes())
    return dict(
        manifest_sha256=n.reg.DIGEST,
        release=n.reg.RELEASE,
        holders=reference["holders"],
        continuing_marks=[0, 5, 10],
        order=n.LABELS,
        support_gram=gram.tolist(),
        determinant_mod_101=det,
        reference_mismatch=rounded(4 * (1 - raw[:, 0]) / 9),
        mismatch_derivatives_Y1_Y3=rounded(-4 * raw[:, 1:] / 9),
        traces_blank_Y1_Y3=rounded(cov.trace(axis1=-1, axis2=-2)),
        deficit_eigenvalues=rounded(np.linalg.eigvalsh(defect)),
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
