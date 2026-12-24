"""Cross-check the real service, actuator conjugation, spectral predictions and receipts."""

import json
from itertools import product
from math import sin, pi
from pathlib import Path

import numpy as np
from flint import ctx
from scipy.linalg import expm

from ..return_vote.frames import R, ports, opposite, turns
from . import audit, drive, exact, read, run


def test_signed_instrument():
    assert exact.check() == 144
    labels, margin = drive.calibration()
    assert len(labels) == 24 and margin > 0.1009
    for i, ring in enumerate(R):
        perm = list(ports)
        for indices in (ring, tuple(opposite[j] for j in ring)):
            for j, k in enumerate(indices):
                perm[k] = indices[(j + 1) % 5]
        expected = np.eye(13)[:, [*perm, 12]]
        pulse = drive.D[opposite[i]] - drive.D[i]
        np.testing.assert_allclose(
            expm(-pi / (5 * sin(pi / 5)) * pulse), expected, atol=2e-14, rtol=0
        )
    for f in turns:
        axes = [*f, 12]
        for a in (drive.base.A0, drive.base.A1):
            np.testing.assert_array_equal(a[list(f)][:, axes][:, :, axes], a)
    np.testing.assert_allclose(
        np.diff(read.VALUES, axis=1)[:, 1] / np.diff(read.VALUES, axis=1)[:, 0],
        drive.base.phi,
        rtol=1e-14,
    )


def test_polarizer_inverse_and_turns():
    # By the chart check above, driving port zero and scanning all 144
    # polarizer pairs covers each orbit. Include the two coincident cases.
    with ctx.workprec(drive.BITS):
        axes = drive.directions()
        frames = sorted(turns)[2:7]
        for n in run.RETURNS:
            prediction = read.forecast(n)[0][0]
            for i, j in product(ports, repeat=2):
                start = drive.encode(axes[i], axes[j])
                out = drive.circulate(start, 0, frames, n)
                u, v = drive.decode(out)
                again = drive.encode(u, v)
                assert all(0 in out[h, 0] - again[h, 0] for h in ports)
                a, b = np.asarray([u, v], dtype=float)
                rates = (1 + read.X @ a) * (1 + read.X @ b)
                np.testing.assert_allclose(
                    rates / rates.sum(), prediction[i, j], rtol=0, atol=1e-13
                )


def test_measure_and_compare():
    labels, _ = drive.calibration()
    for size in run.SEEDS:
        plans = run.setup(size)[2]
        books = [
            json.loads(json.dumps(run.trial(size, 23234003, n))) for n in run.RETURNS
        ]
        other = [{} for _ in books]
        audit.ledger(books, other, plans, labels)
        for book, counts in zip(books, other, strict=True):
            x, _ = read.extract(book, plans, labels)
            assert len(x) == 12
            for p, u, v, y in x:
                i, j, g = audit.align(p, u, v)
                counts[i, j][g[y]] -= 1
            assert not any(any(row) for row in counts.values())


def test_book_receipts():
    path = Path(__file__).parent
    data = json.loads((path / "measured.json").read_bytes())
    summary = json.loads((path / "counts.json").read_bytes())
    audit.verify(summary, data)
    for size in run.SEEDS:
        for n in run.RETURNS:
            result = data[str(size)]["panels"][str(n)]
            assert result["estimate"]["best"] == n
            assert result["estimate"]["retained"] == (
                [0, 1] if (size, n) == (80, 0) else [n]
            )
            assert not result["rejected"]
            assert sum(result["actual"]) == 12 * len(run.SEEDS[size])
            assert (result["log_product"] > np.log(1000)) == bool(n)
