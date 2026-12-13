"""Read one chosen transition from two possible times of a local question."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from ...research.free_records.box import cli
from . import charge_energy as c


def panel(ref):
    s, _ = c.launch_floor.setup(ref["setting"])
    _, u, _ = c.lapse.visits(s)
    w, v = c.multipliers(u)
    e = v[:, 0]
    j = np.argmin(abs(w - w[0] - ref["phase_gap_per_sweep"]))
    odd = v[:, j]
    assert abs(w[j] - w[0] - ref["phase_gap_per_sweep"]) < 1e-11
    r = np.vstack([np.ones(6), ref["response"][:5]])
    row = np.linalg.inv(r)[3]
    effects = c.histories(s)[:6]
    meter = np.zeros_like(effects)
    for weight in c.lapse.blind()[::-1]:
        meter = u.conj().T @ meter @ u + weight * effects

    def measure(x):
        # Include *all* failures. No normalization of the selected vector.
        y = c.diagonal(meter, x[:, None]).ravel()
        target = float(abs(np.vdot(odd, x)) ** 2)
        assert abs(row @ y - target) < c.BUDGET * np.linalg.norm(row, 1)
        return dict(rates=y.tolist(), read=float(row @ y), target=target)

    upper = np.array(s.words)[:, 2] == 4
    lower = np.array(s.words)[:, 2] == 5
    initial = measure(upper * e)
    rows = []
    for delay in (1, 22, 23):
        size = np.linalg.norm(upper * e)
        early = size * s.evolve(2 * delay, upper * e / size)
        late = upper * s.evolve(2 * delay, e)
        rows.append(
            dict(
                sweeps=delay,
                plus=measure((early + late) / 2),
                minus=measure((early - late) / 2),
                phase_prediction=float(
                    initial["read"] * np.cos(delay * ref["phase_gap_per_sweep"])
                ),
                duration_prediction=float(
                    initial["read"] * np.cos(2 * delay * ref["low_duration_gap"])
                ),
            )
        )
    return dict(
        gain=float(np.linalg.norm(row, 1)),
        initial=initial,
        lower_control=measure(lower * e),
        comparisons=rows,
    )


def read(mounted=False):
    path = Path(c.__file__).with_suffix(".json")
    data = path.read_bytes()
    ref = json.loads(data)
    if mounted:
        raise ValueError("Uses deposited triple calibration only")
    return dict(
        release=ref["release"],
        run=ref["run"],
        manifest_sha256=ref["manifest_sha256"],
        charge_energy_sha256=sha256(data).hexdigest(),
        rates=["pass", *ref["rates"]],
        panels={key: panel(t) for key, t in ref["panels"].items()},
    )


if __name__ == "__main__":
    cli(read, __file__)
