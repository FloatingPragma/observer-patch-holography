"""Counter's late position density given every rate and load decision."""
import json
from pathlib import Path

import numpy as np
from scipy.linalg import cholesky, solve_triangular

from ..unison import reader
from ..unison.round_screen import geometry, law
from . import counter, lift, read

HERE = Path(__file__).parent
NAMES = ("counter", "diagonal", "omitted", "common", "dipole")


def position_columns(tape):
    opening = np.column_stack(((tape["lo"] + tape["hi"]) / 2, tape["rate"][:, :, 0]))
    closing = np.column_stack((tape["close"], tape["rate"][:, :, 2]))
    return np.stack((opening, closing), axis=1)


def increments(c, rate, drive, d, positions, *, omit=False, diagonal=False, start=0):
    """Sequential log densities of the rates with position columns from start.

    start = len(rate) integrates out every position report. Recoil stays fixed.
    Return raw position density including every direction orthogonal to the meter.
    """
    h, s = law.H, law.S
    G, m2 = read.matrices(c)
    q = G.shape[1]
    I = np.eye(q)
    L = G.T @ G
    recoil = s / 4 * (L + m2 * I)
    B = np.vstack((G, np.sqrt(m2) * I))
    # Orthogonal compression with the density of discarded pure noise restored.
    basis, R = np.linalg.qr(B, mode="reduced")
    proj = positions @ basis
    remainder = positions - proj @ basis.T
    extra = -.5 * (s * np.sum(remainder**2, axis=2)
                   + (len(B) - q) * np.log(2 * np.pi / s))
    x, p = slice(0, q), slice(q, 2*q)
    mean = np.zeros(2*q)
    cov = 1.5 * np.eye(2*q)
    U = np.sqrt(c.area)

    def measure(block, reading, gain, noise):
        cross = gain @ cov[block, :]
        chol = cholesky(cross[:, block] @ gain.T + noise * I, lower=True)
        z = solve_triangular(chol, reading - gain @ mean[block], lower=True)
        W = solve_triangular(chol, cross, lower=True)
        mean[:] += W.T @ z
        cov[:] -= W.T @ W
        return -.5 * (z @ z + q * np.log(2 * np.pi)) - np.log(chol.diagonal()).sum()

    def shear(out, src, F, noise):
        mean[out] += F @ mean[src]
        cov[out, :] += F @ cov[src, :]
        cov[:, out] += cov[:, src] @ F.T
        cov[out, out] += noise

    logs = np.zeros(len(rate))
    for t, share in enumerate(d):
        V = m2 * share
        if not omit:
            V += (L @ (U * share)) / (4 * U)
        K = G.T @ (G * share[c.edges].mean(axis=1)[:, None]) + np.diag(V)
        if diagonal:
            K = np.diag(K.diagonal())
        F = -h / 2 * K
        if t >= start:
            logs[t] += measure(x, proj[t, 0], R, 1/s) + extra[t, 0]
        shear(p, x, F, recoil)
        mean[p] += drive[t]
        logs[t] += measure(p, rate[t], I, 1/(2*s))
        shear(x, p, h * np.diag(share), s/2 * I)
        if t >= start:
            logs[t] += measure(x, proj[t, 1], R, 1/s) + extra[t, 1]
        shear(p, x, F, recoil)
        cov[:] = (cov + cov.T) / 2
    return logs


def audit(folder, archive, dipole):
    log, tape, _, receipts = read.receive(folder)
    if receipts != archive["receipts"] or folder.name != dipole["key"]:
        raise ValueError("wrong trial")
    if tape["rate"][:, :, 3].any():
        raise ValueError("unexpected launch")
    c = geometry.chart(log["faces"])
    G, m2 = read.matrices(c)
    r = tape["rate"][:, :, 1]
    pos = position_columns(tape)
    flow = reader.verify(log, dict(lo=tape["lo"], hi=tape["hi"], rate=r,
                                   close=tape["close"]))[0]
    drive = flow @ G
    d = counter.replay(c, r)
    start = len(r) // 2
    avg = (d @ c.area) / c.area.sum()
    controls = dict(common=np.broadcast_to(avg[:, None], d.shape),
                    dipole=lift.dipole(c, d)[0])
    scores = {}
    for name in NAMES:
        share = controls.get(name, d)
        opts = dict(diagonal=name == "diagonal", omit=name == "omitted")
        rate = increments(c, r, drive, share, pos, **opts, start=len(r))
        joint = increments(c, r, drive, share, pos, **opts, start=start)
        np.testing.assert_allclose(joint[:start], rate[:start], rtol=0, atol=1e-9)
        diff = None
        if name != "diagonal":
            reference = read.likelihood(r, drive, G, m2, share, c.edges,
                                        action=True, curvature=name != "omitted")[:, 0]
            key = "reserve" if name == "counter" else name
            published = (dipole["log_projection"] if name == "dipole"
                         else archive["scores"][key]["log_rate"])
            diff = float(max(abs(rate-reference).max(), abs(rate-published).max()))
            if diff > 1e-8:
                raise ArithmeticError("rate disagreement")
        scores[name] = dict(rate=float(rate[start:].sum()),
                            joint=float(joint[start:].sum()),
                            conditional=float((joint-rate).sum()),
                            max_rate_error=diff)
    gains = {n: {k: scores["counter"][k]-scores[n][k]
                 for k in ("rate", "joint", "conditional")} for n in NAMES[1:]}
    return dict(key=folder.name, writes=len(r), scored_from=start+1,
                position_values=int(pos[start:].size), receipts=receipts,
                scores=scores, gains=gains)


def run():
    archive = json.loads((HERE / "counter.json").read_text())
    trials = []
    for (level, seed), row, dip in zip(counter.FRESH, archive["trials"],
                                       archive["dipole"], strict=True):
        trial = audit(HERE / "records" / f"L{level}-{seed}", row, dip)
        trials.append(trial)
        print(trial["key"], {n: round(g["conditional"], 3)
                             for n, g in trial["gains"].items()}, flush=True)
    total = {n: {k: sum(t["gains"][n][k] for t in trials)
                 for k in ("rate", "joint", "conditional")} for n in NAMES[1:]}
    return dict(trials=trials, gains=total, position_values=sum(t["position_values"] for t in trials))


if __name__ == "__main__":
    result = run()
    print(result["gains"])
    Path(__file__).with_suffix(".json").write_text(json.dumps(result, indent=2, allow_nan=False)+"\n")
