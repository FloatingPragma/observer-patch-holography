"""Resolve the conserved duration comparison on every signed-ten sweep line."""

from functools import lru_cache
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

import numpy as np

from . import steady_pair as s

KEEP = 4.5
DELAY = np.array([0, 2, 3, 4, 10, 12, 14])
BATCH = 96


@lru_cache(maxsize=1)
def full():
    g = s.Guide()
    steps = [g.layer(b) for b in s.LAYERS]
    gens = [g.generator(b) for b in s.LAYERS]
    prices = []
    phases = []
    residual = []
    flags = []
    for j, a, y in g.basis():
        for first in range(0, y.shape[1], BATCH):
            x = g.undo(a @ y[:, first : first + BATCH])
            assert abs(np.linalg.norm(x, axis=0) - 1).max() < 1e-10
            base = x
            d = np.zeros(x.shape[1])
            for u, h in zip(steps, gens, strict=True):
                d += np.einsum("ij,ij->j", x.conj(), h @ x).real
                x = u @ x
            z = np.einsum("ij,ij->j", base.conj(), x)
            z /= abs(z)
            # J identifies a projection of each phase. Suppress the mirror
            # solution before checking the physical residual of the low lines.
            for k in np.flatnonzero(d < KEEP):
                mirror = (1 + 0.271j) / (1 - 0.271j) * z[k].conjugate()
                assert abs(z[k] - mirror) > 0.01
                line = x[:, k] - mirror * base[:, k]
                line /= np.linalg.norm(line)
                base[:, k] = line
                d[k] = 0
                for u, h in zip(steps, gens, strict=True):
                    d[k] += np.vdot(line, h @ line).real
                    line = u @ line
                x[:, k] = line
                dot = np.vdot(base[:, k], line)
                z[k] = dot / abs(dot)
            residual.extend(np.linalg.norm(x - base * z, axis=0))
            phases.extend(z)
            prices.extend(d)
            for k in range(len(z)):
                if d[k] < KEEP:
                    flags.append(
                        (
                            d[k],
                            j,
                            first + k,
                            base[:, k].copy() * np.exp(-1j * np.angle(base[0, k])),
                        )
                    )
    prices = np.array(prices)
    residual = np.array(residual)
    phases = np.array(phases)
    ids = np.argsort(np.angle(phases))
    adjacent = abs(phases[ids] - phases[np.roll(ids, 1)])
    near = np.empty(len(ids))
    near[ids] = np.minimum(adjacent, np.roll(adjacent, -1))
    keys = sorted(flags, key=lambda x: x[0])
    x = np.column_stack([v for _, _, _, v in keys])
    frames = [x]
    for u in steps[:-1]:
        frames.append(u @ frames[-1])
    return np.stack(frames), [(j, k) for _, j, k, _ in keys], prices, residual, near


def four():
    return full()[0][:, :, :4]


def delays(z):
    gaps = np.array([np.angle(a / b) for a, b in combinations(z, 2)])
    m = np.cos(np.outer(np.r_[0, gaps], DELAY - 14.5))
    weights = np.linalg.solve(m, np.eye(7)[0])
    assert np.linalg.svd(m, compute_uv=False)[-1] > 0.01
    assert min(weights) > 0.025 and np.linalg.norm(m @ weights - np.eye(7)[0]) < 1e-12
    witness = np.array([0.9871, 0.0114, 0.3975, -0.2787, -0.0938, -1.0])
    assert min(np.cos(np.outer(np.arange(15), gaps)) @ witness) > 0.0234
    return weights


def read(mounted=False):
    raw = Path(s.__file__).with_suffix(".json").read_bytes()
    bridge = Path(s.__file__).with_name("steady_bridge.json").read_bytes()
    prior = json.loads(raw)
    chart = s.wiring(mounted)
    assert all(prior[k] == val for k, val in chart.items())
    assert json.loads(bridge)["chart"] == chart
    v, keys, p, e, gap = full()
    order = np.argsort(p)
    low = order[:8]
    assert len(p) == 6300 and len(keys) == 8
    rho = e + 1.1e-10
    assert min(gap) > 1.6e-7 and max(rho / gap) < 0.005
    assert max(e[low]) < 1e-11
    assert min(gap[low]) > 9e-5
    assert min((p - 65 * rho / gap - 1e-8)[order[8:]]) > 4.55
    det = s.p.e.projection()[1]
    leak = []
    for x in v:
        t = np.einsum("i,kij->kj", det, x.reshape(-1, 5, 8))
        leak.append((abs(t) ** 2).sum(0))
    g = s.Guide()
    x = v[0, :, :4]
    z = np.diag(x.conj().T @ (g.layer(s.LAYERS[-1]) @ v[-1, :, :4]))
    weights = delays(z)
    return dict(
        **chart,
        steady_sha256=sha256(raw).hexdigest(),
        bridge_sha256=sha256(bridge).hexdigest(),
        sector=len(p),
        lines=[[int(j == s.INDICES[1]), k] for j, k in keys],
        unit=s.UNIT,
        duration=np.rint(p[low] * s.UNIT).astype(int).tolist(),
        determinant=np.rint(s.UNIT * np.array(leak)).astype(int).tolist(),
        phases=np.rint(-np.angle(z) * s.UNIT).astype(int).tolist(),
        paired_delays=DELAY.tolist(),
        weights=np.rint(weights * s.UNIT).astype(int).tolist(),
    )


verify = s.replay("duration", "determinant", "phases", "weights")
if __name__ == "__main__":
    s.p.e.cli(read, __file__, verify=verify)
