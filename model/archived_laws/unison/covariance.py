"""Centered field test from one delivered Unison record, without a release probe."""

import argparse
import json
from pathlib import Path

import numpy as np

from ..chime_v2.native_monitor import estimate
from . import observer, reader

WIDTH = 8
OUTPUT = Path(__file__).with_name("covariance.json")


def _instrument(k, h, s, width=WIDTH):
    """Map two normalized opening variables and six independent noise terms per write to reports."""
    w = np.sqrt(k * (1 - h * h * k / 4))
    f = np.sqrt(k)
    x = np.zeros((len(k), 2 + 6 * width))
    p = np.zeros_like(x)
    x[:, 0], p[:, 1] = 1 / np.sqrt(w), np.sqrt(w)
    rows = []
    for i in range(width):
        j = 2 + 6 * i
        for half in (0, 1):
            rows.append(f[:, None] * x)
            rows[-1][:, j] = 1 / np.sqrt(s)
            p -= h * k[:, None] * x / 2
            p[:, j + 1] = np.sqrt(s * k / 4)
            if not half:
                rows.append(p.copy())
                rows[-1][:, j + 2] = 1 / np.sqrt(2 * s)
                x += h * p
                x[:, j + 3] = np.sqrt(s / 2)
                j += 4
    M = np.stack(rows, axis=1)
    L, D = M[:, :, :2], M[:, :, 2:]
    Q = D @ D.transpose(0, 2, 1)
    # Generalized least squares. No assumed opening covariance enters these weights.
    LTQ = np.linalg.solve(Q, L).transpose(0, 2, 1)
    W = np.linalg.solve(LTQ @ L, LTQ)
    inverse_error = float(np.max(np.abs(W @ L - np.eye(2))))
    if inverse_error > 1e-10:
        raise ArithmeticError("unresolved quadratures")
    N = W @ Q @ W.transpose(0, 2, 1)
    np.testing.assert_array_equal(Q[:, 0, -1], 0)
    return W, N, w, inverse_error


def _prefix(k, y, p, z, drive, starts, h, s):
    """Save forecasts BEFORE each selected block. Update through all previous reports."""
    x0 = np.zeros_like(k)
    p0 = np.zeros_like(k)
    a, b = np.full_like(k, 1.5), np.full_like(k, 1.5)
    c = np.zeros_like(k)
    f = np.sqrt(k)
    out = []
    for t in range(starts[-1] + 1):
        if t in starts:
            out.append(np.stack([x0, p0, a, b, c]))
        if t == starts[-1]:
            break
        for half, data in enumerate((y[t], z[t])):
            v = k * a + 1 / s
            delta = (data - f * x0) * f / v
            x0 += a * delta
            p0 += c * delta
            a, b, c = a - k * a**2 / v, b - k * c**2 / v + k * s / 4, c / (s * v)
            d = h * k / 2
            p0 -= d * x0
            b, c = b - 2 * d * c + d**2 * a, c - d * a
            if not half:
                p0 += drive[t]
                v = b + 1 / (2 * s)
                delta = (p[t] - p0) / v
                x0 += c * delta
                p0 += b * delta
                a, b, c = a - c**2 / v + s / 2, b - b**2 / v, c / (2 * s * v)
                x0 += h * p0
                a, c = a + 2 * h * c + h**2 * b, c + h * b
    return np.stack(out, axis=1)


def _residual(k, y, p, z, drive, starts, h, x0, p0, gain, width=WIDTH):
    # The forecasts inside a block use only its preceding reports and recorded loads.
    x, v = x0.copy(), p0.copy()
    rows = []
    for t in range(width):
        pos = starts + t
        rows.append(y[pos] - np.sqrt(k) * x)
        v += gain * drive[pos] - h * k * x / 2
        rows.append(p[pos] - v)
        x += h * v
        rows.append(z[pos] - np.sqrt(k) * x)
        v -= h * k * x / 2
    return np.stack(rows, axis=-1)


def _stat(values):
    per_block = values.mean(axis=1)
    return dict(
        mean=float(per_block.mean()),
        block_se=float(per_block.std(ddof=1) / np.sqrt(len(per_block))),
    )


def _panel(k, y, p, z, drive, starts, h, s):
    W, N, w, err = _instrument(k, h, s)
    args = (k, y, p, z, drive, starts, h)
    x0, p0, a, b, c = _prefix(*args, s)
    residual = _residual(*args, x0, p0, 1)
    omitted = _residual(*args, x0, p0, 0)
    axes = np.einsum("kij,bkj->bki", W, residual)
    lost = np.einsum("kij,bkj->bki", W, omitted)
    xx, pp = (axes**2 - np.diagonal(N, axis1=1, axis2=2)).transpose(2, 0, 1)
    xp = axes[:, :, 0] * axes[:, :, 1] - N[:, 0, 1]
    noise = np.trace(N, axis1=1, axis2=2)
    # An unweighted endpoint product. The first pointer noise does not enter the last.
    lagged = 2 * w / k * residual[:, :, 0] * residual[:, :, -1]
    angle = WIDTH * 2 * np.arcsin(h * np.sqrt(k) / 2)
    wave = np.cos(angle)
    expected = 2 * (w * a * wave + c * np.sin(angle))

    def group(mask):
        def stat(X):
            return _stat(X[:, mask])

        count = int(mask.sum())
        samples = count * len(starts)

        def model_se(A, B, C):
            # Gaussian squared-norm variance for each independent normalized pair.
            trace_square = (
                (A + N[:, 0, 0]) ** 2
                + (B + N[:, 1, 1]) ** 2
                + 2 * (C + N[:, 0, 1]) ** 2
            )
            values = np.broadcast_to(trace_square, a.shape)
            return float(np.sqrt(2 * values[:, mask].sum()) / samples)

        direction = (wave - 1) / np.mean((wave[mask] - 1) ** 2)
        return dict(
            modes=count,
            products=samples,
            amplitude=stat(xx + pp),
            finite_prediction=float((w * a + b / w)[:, mask].mean()),
            finite_model_se=model_se(a * w, b / w, c),
            quiet=1.0,
            quiet_model_se=model_se(0.5, 0.5, 0),
            doubled=2.0,
            doubled_model_se=model_se(1, 1, 0),
            opening_product=float((1.5 * (w + 1 / w))[mask].mean()),
            opening_product_se=model_se(1.5 * w, 1.5 / w, 0),
            mean_subtracted_noise=float(noise[mask].mean()),
            without_block_transfers=stat(np.sum(lost**2, axis=-1) - noise),
            twice_xx=stat(2 * xx),
            twice_pp=stat(2 * pp),
            twice_xp=stat(2 * xp),
            lagged_product=stat(lagged),
            lagged_finite=float(expected[:, mask].mean()),
            lagged_quiet=float(wave[mask].mean()),
            lagged_frozen=1.0,
            wave_vs_frozen=stat((lagged - 1) * direction),
            contrast_finite=float(((expected - 1) * direction)[:, mask].mean()),
        )

    return dict(
        h=float(h),
        s=float(s),
        left_inverse_error=err,
        held=group(k < 6),
        long=group(k < 1),
        lowest=group(np.isclose(k, k.min(), atol=1e-9, rtol=0)),
    )


def audit(address=3, *, available=False):
    log, tape, hands, receipt = observer.receive(level=address, who=0)
    if hands.shape != (log["passes"], len(log["faces"])):
        raise ValueError("inconsistent active clock")
    J = reader.verify(log, tape)[0]
    inp = reader.basis_inputs(log, tape, J)
    k = inp["k"][1:]
    y, p, z, drive = inp["y"], inp["p"][:, 1:], inp["z"], inp["d"]
    train = estimate(k, y, z, p, k >= 6, drive)
    M = int(len(log["faces"]) ** 0.75)
    if not available and log["passes"] < M:
        raise ValueError("insufficient active passes")
    starts = np.arange(M // 2, min(log["passes"], M) - WIDTH + 1, WIDTH)
    if len(starts) < 2:
        return dict(receiver=receipt, horizon=M, passes=log["passes"], block_starts=[])
    keep = k < 6
    values = [k[keep], *(a[:, keep] for a in (y, p, z, drive)), starts]
    s = float(inp["s"])
    # Remove all records from the final block onward. No prefix forecast may change.
    prefix = _prefix(*values, 1 / 3, s)
    trimmed = [values[0], *(a[: starts[-1]] for a in values[1:-1]), starts]
    np.testing.assert_array_equal(prefix, _prefix(*trimmed, 1 / 3, s))
    adjusted = 4 / float(np.mean((tape["lo"] - tape["hi"]) ** 2))
    nominal = _panel(*values, 1 / 3, s)
    measured = _panel(*values, train["h"], adjusted)
    return dict(
        receiver=receipt,
        load_sha256=log["records_sha256"],
        passes=log["passes"],
        horizon=M,
        prefix=int(starts[0]),
        block_starts=(starts + 1).tolist(),
        block_width=WIDTH,
        train=train,
        calibrated=nominal,
        measured_sensitivity=measured,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    parser.add_argument("--available", action="store_true")
    args = parser.parse_args()
    if args.available:
        followup = [audit(a, available=True) for a in ("repeat", "prospective")]
        OUTPUT.with_name("available.json").write_text(
            json.dumps(followup, indent=2, allow_nan=False) + "\n"
        )
        for row in followup:
            print(
                row["passes"],
                row["block_starts"],
                row.get("calibrated", {}).get("held", {}).get("amplitude"),
            )
        raise SystemExit
    result = audit()
    if args.write:
        OUTPUT.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    else:

        def verify(target, value):
            if isinstance(value, dict):
                if target.keys() != value.keys():
                    raise ValueError("changed result keys")
                for key in value:
                    verify(target[key], value[key])
            elif isinstance(value, float):
                np.testing.assert_allclose(target, value, rtol=1e-8, atol=1e-10)
            elif target != value:
                raise ValueError("changed record")

        verify(json.loads(OUTPUT.read_text()), result)
    print(json.dumps(result["calibrated"], indent=2, allow_nan=False))
