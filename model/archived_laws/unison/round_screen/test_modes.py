"""Projector invariance, angular redistribution and the actual three pulse rays."""

import json
import numpy as np

from . import modes


def test_trace_and_quadratic_control():
    rng = np.random.default_rng(51)
    basis = rng.normal(size=(25, 25))
    basis[:, 0] = 1
    v, _ = np.linalg.qr(basis)
    w = np.full(25, 1 / 25)
    graph, ray = [], []
    for degree, g in enumerate(modes.bands.groups()):
        shell = v[:, g]
        q = shell @ shell[0]
        graph.append(25 * (shell @ shell.T) / (2 * degree + 1))
        ray.append(25 * np.outer(q, q) / (q @ q))
    for data, expected in ((graph, 0), (ray, 2 / 3)):
        np.testing.assert_allclose(np.diagonal(data, axis1=1, axis2=2) @ w, 1)
        result = modes.product_check(
            np.stack(data), w, np.ones((5, 5)), np.arange(5) + 0.5, np.stack(graph)
        )
        # P_1 times itself has uniform coefficient 1/3. The trace-preserving
        # single-ray kernel has integrated squared norm 1 instead.
        np.testing.assert_allclose(result["alpha_shift"][2], expected, atol=1e-13)


def test_replay_and_launch_selectivity():
    result = modes.run()
    saved = json.loads(modes.OUTPUT.read_text())
    assert [row["seed"] for row in result["runs"]] == [1804, 2804, 3804]
    for run, prior in zip(result["runs"], saved["runs"], strict=True):
        assert run["receipts"] == prior["receipts"]
        for a, b in zip(run["rates"], prior["rates"], strict=True):
            for key in a:
                np.testing.assert_allclose(a[key], b[key], atol=1e-9)
    dims = [[b["multiplicity"] for b in s["branches"]] for s in result["shells"]]
    assert dims == [[1], [3], [5], [3, 4], [5, 4]]
    for shell, prior in zip(result["shells"], saved["shells"], strict=True):
        assert shell["branches"][0]["within_shell_fraction"] > 1 - 1e-12
        for key in ("principal_sine", "relative_to_graph", "max_kernel_error"):
            np.testing.assert_allclose(shell[key], prior[key], atol=1e-10)
    assert result["shells"][-1]["principal_sine"] > 0.008
    for key in ("products", "ray_only"):
        for item in saved[key]:
            np.testing.assert_allclose(result[key][item], saved[key][item], atol=1e-10)
