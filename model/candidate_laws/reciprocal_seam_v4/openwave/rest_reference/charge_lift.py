"""Resolve the short two-contact generator on six stationary lines per triple."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from ...research.free_records.box import cli
from . import switch_action as r

PHASE_RADIUS = 0.000246


def calibrate(s):
    """Supply each stationary ray. Read the price from repeats, not its eigenvalue."""
    h, u, _ = r.c.lapse.visits(s)
    rank = np.eye(6)[
        [s.words.index(tuple({0: 4, 4: 0, 5: 5}[x] for x in w)) for w in s.words]
    ]
    rays = []
    lines = []
    for odd in (0, 1):
        _, x = np.linalg.eigh((-1) ** odd * rank)
        basis = x[:, -3:]
        _, y = np.linalg.eig(basis.T @ u @ basis)
        batch = []
        for ray in (basis @ y).T:
            rec = r.record(s, h, ray, odd)
            batch.append((rec["phase"], ray, rec["visits"]))
        for _, ray, visits in sorted(batch, key=lambda a: a[0]):
            rays.append(ray)
            lines.append(dict(odd=bool(odd), visits=visits))
    return np.column_stack(rays), lines


def panel(ref):
    s, _ = r.c.launch_floor.setup(ref["setting"])
    rays, lines = calibrate(s)
    q = np.array([sum(m["angle"] for m in line["visits"]) for line in lines])
    assert np.argmin(q) == 0
    excess = q - q[0]
    response = np.vstack([np.ones(6), ref["response"][:5]])
    coef = np.linalg.solve(response.T, excess)
    gain = float(np.linalg.norm(coef[1:], 1))
    err = gain * r.c.BUDGET + 1e-9
    a, b = np.eye(6)[[s.words.index(w) for w in ((5, 4, 0), (4, 0, 5))]]
    launches = dict(
        sharp=s.launch(),
        correlated=(a + 1j * b) / np.sqrt(2),
        passive_low=rays[:, 0],
        odd_low=rays[:, 3],
    )
    trials = {}
    for key, launch in launches.items():
        estimate = coef @ np.r_[1, ref["trials"][key]["rates"]]
        direct = excess @ abs(rays.conj().T @ launch) ** 2
        trials[key] = dict(excess=float(estimate), direct=float(direct))
    return dict(
        setting=ref["setting"],
        phase_per_sweep=q.tolist(),
        phase_radius=PHASE_RADIUS,
        phase_gain=gain,
        charge_radius=err,
        excess_radius=err + 2 * PHASE_RADIUS,
        trials=trials,
        lines=lines,
    )


def read(mounted=False):
    if mounted:
        raise ValueError("Uses deposited calibration only")
    paths = [
        Path(__file__).with_name(k + ".json")
        for k in ("charge_energy", "switch_action")
    ]
    raw = {p.name: p.read_bytes() for p in paths}
    ref, switch = map(json.loads, raw.values())
    hashes = {name: sha256(data).hexdigest() for name, data in raw.items()}
    assert switch["inputs"]["charge_energy.json"] == hashes["charge_energy.json"]
    assert switch["manifest_sha256"] == ref["manifest_sha256"]
    return dict(
        release=ref["release"],
        run=ref["run"],
        manifest_sha256=ref["manifest_sha256"],
        inputs=hashes,
        units="radians per sweep of two continuing counts of A",
        panels={key: panel(v) for key, v in ref["panels"].items()},
        absolute_rest_energy=None,
    )


if __name__ == "__main__":
    cli(read, __file__)
