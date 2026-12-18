"""Test an infinitesimal depth displacement using only the witness reader."""

import json
from pathlib import Path
import numpy as np

if __package__:
    from . import witness_reader as reader
else:
    import witness_reader as reader


def products(blocks):
    # Independent groups avoid squaring the same counting noise.
    aa = 4 * (blocks[0] * blocks[1] + blocks[2] * blocks[3]) / 2
    bb = 128 * np.pi**2 * np.prod(blocks, axis=0)
    return aa, bb


def matrices(p):
    y, j, r = reader.held(p, reader.fit(p))

    # Each named detector takes the corner reading minus the sphere mean.
    def center(a):
        return a - a.mean(axis=1, keepdims=True)

    x = center(y) - 0.5j * center(j)
    late = center(r)
    return np.array(
        [
            a.T @ b / len(a)
            for a, b in zip(np.array_split(late, 64), np.array_split(x, 64))
        ]
    )


def discrepancy(groups, step):
    # Flat wave equation: normal second derivative = time second derivative
    # minus surface Laplacian. Use a centred difference and the learned stencil.
    return translation_test(*products(groups), step)


def translation_test(AA, BB, step):
    n = len(step)
    lap = step - 2 * np.eye(n)
    a = AA[1]
    M = AA[0] + AA[2] - 2 * a - (lap @ a + a @ lap.T) / 2
    B = BB[1]
    # Best nonnegative relative gain squared on diagonal pairs only.
    diagonal = np.eye(n, dtype=bool)

    def gain(mask):
        return float(-np.vdot(B[mask], M[mask]).real / np.vdot(B[mask], B[mask]).real)

    fitted = max(0.0, gain(diagonal))
    corrected = M + fitted * B

    def pair(x):
        return [float(x.real), float(x.imag)]

    # Common spatial average selects a second comparison without graph labels.
    return dict(
        diag_gain_squared=fitted,
        all_gain_unrestricted=gain(np.ones_like(diagonal)),
        a2_diagonal=pair(a.diagonal().mean()),
        normal_b2_diagonal=pair(B.diagonal().mean()),
        predicted_b2_diagonal=pair(-M.diagonal().mean()),
        diagonal_error=pair(corrected.diagonal().mean()),
        off_diagonal_error=pair(corrected[~diagonal].mean()),
        uncorrected_norm=float(np.linalg.norm(M)),
        error_norm=float(np.linalg.norm(corrected)),
        off_diagonal_ratio=float(
            np.linalg.norm(corrected[~diagonal]) / np.linalg.norm(M[~diagonal])
        ),
    )


def run():
    p = [reader.load(reader.FOLDER / f"{i}.npz") for i in range(1, 4)]
    step = reader.estimate(p[:2])[0]
    blocks = np.stack([matrices(v) for v in p], axis=1).reshape(4, 16, 3, 12, 12)
    full = discrepancy(blocks.mean(axis=1), step)
    loo = [
        discrepancy(np.delete(blocks, i, axis=1).mean(axis=1), step) for i in range(16)
    ]
    se = {k: (np.std([v[k] for v in loo], axis=0) * np.sqrt(15)).tolist() for k in full}
    # Positive control in the same second-difference convention. A single
    # narrow temporal line, flat spatial profile, normal coefficient 2.
    wave = np.exp(-1j * np.arange(1, 4) * 0.8)[:, None, None] * np.ones((1, 2, 2))
    second = (2 - 2 * np.cos(0.8)) * wave / 4
    control = translation_test(wave, second, 2 * np.eye(2))
    if abs(control["diag_gain_squared"] - 4) > 1e-9 or control["error_norm"] > 1e-10:
        raise ArithmeticError("positive control failed")
    return dict(translation=full, conditional_jackknife_se=se, positive_control=control)


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = run()
    path = Path(__file__).parent / "depth.json"
    if args.write:
        path.write_text(json.dumps(result, allow_nan=False, indent=2) + "\n")
    else:
        stored = json.loads(path.read_text())
        for part in result:
            for k in result[part]:
                np.testing.assert_allclose(result[part][k], stored[part][k], atol=1e-8)
    print(result)
