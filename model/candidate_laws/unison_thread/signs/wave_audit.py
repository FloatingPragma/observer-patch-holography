"""Second L2-1602001 reader. An optional run directory checks the two full seals.

The fit uses conditional loop means with the same observed opening and signed
transfers. No alternative transfer process or independent replicated run is
implied. The null needs independent Gaussian detector errors after conditioning.
"""

import json
import sys
from hashlib import sha256
from math import exp, factorial, log, sqrt
from pathlib import Path

import numpy as np
from scipy.linalg import helmert
from scipy.optimize import brentq

from ...chime import ports, sphere
from ...unison_loom import connection
from ...unison_weave.law import setup
from .. import law

HERE = Path(__file__).parent
WAVE = HERE / "wave"
N = 11


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def receipts(root, manifest, info, contact, y):
    """Only the replay check sees full journals and private seed labels."""
    if digest(root / "manifest.json") != digest(WAVE / "manifest.json"):
        raise ValueError("changed run")
    sec = manifest["cases"]["ordinary"]
    src = root / "ordinary"
    if set(sec["files"]) != {"home.json", "pass.npz", "versions.npz"} or any(
        digest(src / f) != h for f, h in sec["files"].items()
    ):
        raise ValueError("archive mismatch")
    log = json.loads((src / "home.json").read_bytes())
    with np.load(src / "pass.npz") as t, np.load(src / "versions.npz") as b:
        sample = log, dict(t), dict(b)
    law.audit(*sample)
    for home, receipt in zip((0, 319), sec["seals"], strict=True):
        head, tape, _, seal = law.deliver(*sample, home)
        if (
            seal != receipt
            or seal["receiver"] != home
            or "seed" in head
            or head["passes"] != sec["writes"]
            or any(
                info[k] != head[k]
                for k in (
                    "ballots",
                    "neighbors",
                    "partners",
                    "faces",
                    "initial_loads",
                    "level",
                )
            )
        ):
            raise ValueError("wrong delivery")
        np.testing.assert_array_equal(
            sphere._codes(info), sphere._codes(head)[:, : 3 * N]
        )
        for key, x in {**contact, "rate": y}.items():
            np.testing.assert_array_equal(x, tape[key][: len(x)], strict=True)
    return [r["receiver"] for r in sec["seals"]]


def forecasts(info, lab, x):
    """Native force using upper gains. A separate closed expression omits that force."""
    mesh = connection.Mesh(info)
    a, b = mesh.ends.T
    words = sphere._codes(info).reshape(320, N, 3).transpose(1, 0, 2).astype(int)
    slot = lab[:, b] == a[None, :, None]
    if np.any(slot.sum(-1) != 1):
        raise ValueError("incomplete contacts")
    upper = (slot * words[:, b]).sum(-1)
    gain = upper // 27 - upper // 3 % 3
    axis = setup(info)[-1]
    z = np.expm1(1j * x[:, None, None] / np.sqrt(12))
    u = np.eye(5) + ports.P[axis] * z + ports.Q[axis] * z.conj()
    e = np.zeros_like(u)
    full = []
    for i in range(N):
        loops, gradient = mesh.evaluate(u)
        full.append(connection.channels(loops))
        if i < N - 1:
            u, e = mesh.step(u, e, gain[i], gradient)
    # One central increment on write s contributes on all t-s drifts before t.
    t = np.arange(N)
    integrated = np.maximum(t[:, None] - t, 0) @ gain
    turn = np.zeros((N, mesh.size), int)
    for corners, edges, back in mesh.rings:
        turn[:, corners] = (integrated[:, edges] * (1 - 2 * back)).sum(-1)
    first = full[0][:, ::2] + 1j * full[0][:, 1::2]
    fixed = first * np.exp(1j * turn[..., None] * np.array([1 / 9, -1 / 6]))
    return np.stack(full), np.stack((fixed.real, fixed.imag), axis=-1).reshape(
        N, mesh.size, 4
    )


def logtail(x, df):
    u = x / 2
    return log(sum(u**j / factorial(j) for j in range(df // 2))) - u


def basis(d):
    # Helmert differences already remove the constant temporal direction.
    eigen, vectors = np.linalg.eigh(d.T @ d)
    s = np.sqrt(eigen[-1:-5:-1])
    v = vectors[:, -1:-5:-1]
    u = (d @ v) / s
    for g in (u, v):
        np.testing.assert_allclose(g.T @ g, np.eye(4), atol=1e-11, rtol=0)
    if s[-1] < 1e-6:
        raise ValueError("insufficient directions")
    return u, v, s


def distances(stats, expected):
    """Project to the three right-null directions of a best rank-one fit
    to the *true projected mean*. Those directions are fixed given the
    predictors. Twelve noise coordinates remain. The observed best
    distance is at most the true distance plus that noise norm. This
    gives both the null tail bound and a lower confidence bound for
    departures from the specified additive rank-one family.
    """
    gram = stats.T @ stats
    lam = np.linalg.eigvalsh(gram)
    miss = float(np.trace(gram) - lam[-1])
    dev = float(np.linalg.norm(stats - expected) ** 2)
    cut = brentq(lambda x: logtail(x, 12) - log(0.01), 1, 100)
    return dict(
        projected_singular=np.sqrt(lam[::-1]).tolist(),
        surface_error=dev,
        surface_tail=exp(logtail(dev, 16)),
        rank_one_residual=miss,
        rank_one_log_upper=logtail(miss, 12),
        rank_one_upper=exp(logtail(miss, 12)),
        rank_one_cut=cut,
        conditional_norm_lower_99=max(0.0, sqrt(miss) - sqrt(cut)),
    )


def report(root=None):
    plan = json.loads((WAVE / "forecast.json").read_bytes())
    manifest = json.loads((WAVE / "manifest.json").read_bytes())
    info = json.loads((WAVE / "contacts.json").read_bytes())
    if (
        manifest["plan"] != digest(HERE / "WAVE_PLAN.md")
        or manifest["seed"] != 1602001
        or manifest["mode"] != "ordinary"
        or manifest["cases"]["ordinary"]["edge"] is not None
        or plan["inputs"]
        != {
            k: digest(WAVE / k) for k in ("first.npz", "contacts.json", "manifest.json")
        }
        or info["passes"] != N
        or "seed" in info
    ):
        raise ValueError("changed design")
    with np.load(WAVE / "first.npz") as f:
        contact = dict(f)
    full, fixed = forecasts(info, contact["lab"], contact["lo"][0] - contact["hi"][0])
    h = helmert(N).T
    centred = (full - fixed).reshape(N, -1).T @ h / sqrt(3)
    u, v, s = basis(centred)
    np.testing.assert_allclose(s, plan["singular"], rtol=1e-10)
    left = u.T
    right = h @ v
    np.testing.assert_allclose(right.sum(0), 0, atol=1e-12)
    np.testing.assert_allclose(right.T @ right, np.eye(4), atol=1e-12)
    expected = left @ centred @ v
    # No reading or fitted residual has entered the basis.
    y = np.load(WAVE / "answers.npy", allow_pickle=False)
    if y.shape != full.shape or not np.isfinite(y).all():
        raise ValueError("wrong detector window")
    x = left @ (y - fixed).reshape(N, -1).T @ right / sqrt(3)
    return dict(
        plan=manifest["plan"],
        manifest=digest(WAVE / "manifest.json"),
        frozen=digest(WAVE / "forecast.json"),
        answers=digest(WAVE / "answers.npy"),
        receivers_checked=receipts(root, manifest, info, contact, y) if root else [],
        rows=left.shape[1],
        writes=N,
        predicted_singular=s.tolist(),
        **distances(x, expected),
    )


if __name__ == "__main__":
    print(
        json.dumps(
            report(Path(sys.argv[1]) if len(sys.argv) > 1 else None),
            indent=1,
            allow_nan=False,
        )
    )
