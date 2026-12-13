"""Independent signed seam dynamics for the conditional pairs of blank returns."""

import json
from pathlib import Path

import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_04.equal_visit import acquire


def test_signed_histories():
    here = Path(__file__).parent
    data = json.loads((here / "result.json").read_text())
    paired = json.loads(
        (here.parents[1] / "row_23/dressed_scale/result.json").read_bytes()
    )
    chart, c, areas, div, _, archive = acquire.chart(1)
    assert paired["archive_sha256"] == data["archive_sha256"] == archive
    assert [case["contact"] for case in paired["cases"]] == data["contacts"]
    C, D = c.toarray(), div.toarray()
    i, j = [chart.seams.index(tuple(edge)) for edge in data["contacts"]]
    cases = {s: {r["age"]: r for r in data["rows"] if r["sign"] == s} for s in (1, -1)}
    assert cases[1].keys() == cases[-1].keys() and len(data["rows"]) == 2 * len(
        cases[1]
    )
    # For each orientation propagate the A, B and A+B histories. Branch
    # zero has no write. The same initial gradient occurs in all three arms.
    bases = []
    for s in (1, -1):
        q = np.zeros(80)
        for case in paired["cases"]:
            q[case["colours"]] = 1
        q[[5, 14 if s == 1 else 32]] = -3
        e = np.linalg.lstsq(D, q, rcond=None)[0]
        np.testing.assert_allclose(D @ e, q, atol=1e-12)
        bases.extend([e, e, e])
    J = np.zeros((105, 6))
    J[i] = [3, 0, 3, 3, 0, 3]
    J[j] = [0, 3, 3, 0, -3, -3]
    E = np.zeros_like(J)
    phi = np.zeros((27, 6))
    price = J + 2 * np.array(bases).T
    gradient = np.linalg.lstsq(D, D @ J, rcond=None)[0]
    stationary = np.sum(gradient * (gradient + 2 * np.array(bases).T), axis=0) / 18
    phase = np.zeros(6, dtype=np.longdouble)
    # SVD only for the final detector overlaps. No propagation in eigenmodes.
    root = np.sqrt(areas)
    u, h, v = np.linalg.svd(C / root, full_matrices=False)
    assert h[25] > 0.1 and h[26] < 1e-12
    h = h[:26, None]
    nu = h * np.sqrt(1 - h * h / 36)
    for n in range(max(cases[1]) + 1):
        if n in cases[1]:
            a = (u[:, :26].T @ E) / h
            b = v[:26] @ (phi / root[:, None])
            residual = (nu * a + 1j * (b - h * h * a / 6)) / np.sqrt(36 * nu)
            # The two actual arms differ by the same residual after
            # closing either branch of the other contact.
            for index, s in enumerate([1, -1]):
                row = cases[s][n]
                keep = slice(3 * index, 3 * index + 3)
                z = residual[:, keep]
                np.testing.assert_allclose(z[:, 0] + z[:, 1], z[:, 2], atol=5e-10)
                p = phase[keep]
                mixed = float(p[2] - p[1] - p[0])
                assert abs(mixed - row["phase"] / data["unit"]) < 1e-8
                echo = np.zeros((2, 2), complex)
                for k in range(2):
                    for y in range(2):
                        stay = y * z[:, 1 - k]
                        moved = z[:, 2] if y else z[:, k]
                        angle = float((p[2] - p[1 - k]) if y else p[k])
                        echo[y, k] = np.exp(
                            -np.linalg.norm(moved - stay) ** 2 / 2
                            + 1j * (angle + np.vdot(stay, moved).imag)
                        )
                printed = np.array(row["echo"]) / data["unit"]
                np.testing.assert_allclose(
                    echo, printed[0] + 1j * printed[1], rtol=0, atol=1e-8
                )
                np.testing.assert_allclose(
                    abs(echo.mean(0)),
                    np.array(row["local"]) / data["unit"],
                    rtol=0,
                    atol=1e-8,
                )
                signs = s * (echo[0] - echo[1]).imag / 2
                np.testing.assert_allclose(
                    signs, np.array(row["vacuum"]) / data["unit"], rtol=0, atol=1e-8
                )
                # One incoming quantum multiplies the echo by 1-|residual|².
                multiplier = np.vstack((np.ones(2), 1 - abs(z[:, :2]) ** 2))
                assert abs(min(multiplier @ signs) - row["worst"] / data["unit"]) < 1e-8
                # Suppress only the static bill of each history, repriced
                # from the new gradient. Retain both oscillating terms.
                g = stationary[keep]
                rel = np.vstack([g[:2], g[2] - g[1::-1]])
                off = echo * np.exp(1j * n * rel / 6)
                null = multiplier @ ((off[0] - off[1]).imag / 2)
                assert abs(max(abs(null)) - row["no_bill"] / data["unit"]) < 1e-8
        # Integrate the unwrapped action -Jᵀ(J+2e+E)/108 on each history.
        phase -= np.sum(J * (price + E), axis=0) / 108
        phi -= C.T @ (E + J) / 3
        E += C @ (phi / areas[:, None]) / 3
