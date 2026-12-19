"""A separate four-window derivation and a fixed-direction sensitivity check."""

from hashlib import sha256
import json
from pathlib import Path
import sys

import numpy as np
from scipy.linalg import eigvalsh
from scipy.stats import chi2

from . import axes, home, before

HERE = home.HERE


def test_orientation():
    # Synthetic algebra controls only. No extra simulator data.
    P = axes.PLANE
    np.testing.assert_allclose(P.T @ P, np.eye(2), atol=1e-13)
    np.testing.assert_allclose(P.sum(0), 0, atol=1e-13)
    identity = np.eye(2)
    assert axes.rank(identity, identity, identity * 0) is None
    u = np.array([0.6, 0.8])
    first = axes.rank(50 * np.outer(u, u), identity, identity)
    assert first["tails"][0] < axes.ALPHA < first["tails"][1]
    assert axes.rank(10 * identity, identity, identity)["tails"][1] < axes.ALPHA
    rng = np.random.default_rng(62)
    kick = P @ rng.normal(size=(2, 3))
    x = rng.normal(size=(130, 3))
    inp = (x[68:], x, rng.normal(size=x.shape), kick, x @ kick.T)
    a = axes.panel(*inp)
    b = axes.panel(*inp, axes=P @ np.array([[0.6, 0.8], [-0.8, 0.6]]))
    for k in a:
        np.testing.assert_allclose(a[k]["powers"], b[k]["powers"])


def test_pinned():
    data = json.loads((HERE / "axes.json").read_bytes())
    assert data["plan"] == sha256((HERE / "AXES_PLAN.md").read_bytes()).hexdigest()
    assert data["alpha"] == 0.01 / 32
    earlier = json.loads((HERE / "home.json").read_bytes())
    for k in ("long", "short", "held", "before"):
        assert data[k + "_digest"] == (
            json.loads((HERE / "before.json").read_bytes())["manifest"]
            if k == "before"
            else earlier[k + "_digest"]
        )
        for row in data[k]:
            both = all(
                row[m] and row[m]["tails"][1] < axes.ALPHA
                for m in ("magnetic", "electric")
            )
            assert both == (k == "before" and not row["quiet"])
            for key in ("magnetic", "electric"):
                a = row[key]
                if a is None:
                    continue
                x, y = a["powers"]
                np.testing.assert_allclose(
                    a["tails"], [chi2.sf(x + y, 4), chi2.sf(y, 2)]
                )


def verify(packet, rows):
    # Build actual four-write blocks. Do not use the reader's combined coefficients.
    f, quiet, B, impulse = home.channels(packet)
    t = np.arange(64, len(f) - 4)
    if not len(t):
        assert not rows
        return
    y = (packet["lo"] + packet["hi"]) / 2
    ix = t[:, None] + np.arange(4)
    past = -(packet["close"][ix - 4] + np.arange(4)[:, None] * f[ix - 4]).mean(1)
    # An alternative, nonorthogonal basis. Generalized eigenvalues account
    # for the metric on both sides. The signal subspace is unchanged.
    Q = np.array([[1, 1], [-1, 0], [0, -1]])
    for row in rows:
        eligible = quiet[ix].all(axis=1) if row["quiet"] else np.ones(len(ix), bool)
        w = (past @ Q) * eligible[:, None]
        c = w.T @ w
        E = 6 * c - 3 * (w[:-4].T @ w[4:] + w[4:].T @ w[:-4])
        M = 4 * c
        for j in range(1, 4):
            a = w[:-j].T @ w[j:]
            M += (4 - j) * (a + a.T)
        for k, signal, left, right in (
            ("electric", y[t + 4] - y[t] - f[ix].sum(1), E, Q.T @ Q),
            ("magnetic", impulse[ix].sum(1), M, (39 / 25) * (Q.T @ B @ B.T @ Q)),
        ):
            if not np.any(eligible):
                assert row[k] is None
                continue
            cross = w.T @ signal @ Q
            spectrum = eigvalsh(cross.T @ np.linalg.solve(left, cross), right)[::-1]
            np.testing.assert_allclose(spectrum, row[k]["powers"], atol=1e-8, rtol=1e-9)


def audit(first, second, third, fourth):
    data = json.loads((HERE / "axes.json").read_bytes())
    for k, root, case, pin in (
        ("long", first, home.larger.KEY, home.larger.HERE / "level3"),
        ("short", second, home.replicate.KEY, home.larger.HERE / "level3_repeat"),
        ("held", third, home.held.KEY, HERE / "held_l3"),
        ("before", fourth, before.KEY, HERE / "before_l3"),
    ):
        digest, packet = home.extract(root, case, pin)
        assert digest == data[k + "_digest"]
        verify(packet, data[k])
        print(k, "local receiver, both window comparisons matched")


if __name__ == "__main__":
    audit(*map(Path, sys.argv[1:]))
