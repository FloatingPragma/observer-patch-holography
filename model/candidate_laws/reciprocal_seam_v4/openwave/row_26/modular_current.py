"""Two simultaneous odd queries and a local reading of their commutator."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from ..row_27 import patch_clock as clock
from . import echo_energy as echo

OUT = Path(__file__).with_suffix(".json")


def records(rho, x, y, a, b):
    def prob(k):
        return clock.a.mean(rho, k.conj().T @ k)

    # Relative arm phase fixed to -i. Include failed queries in denominator.
    rates = [prob((y + h * x) / 2) for h in (-1j, 1j)]
    marked = (prob(y) + prob(x)) / 4
    read = clock.repeat(b, 1)
    untouched = []
    dephased = []
    for n in (1, 3):
        gate = np.linalg.matrix_power(a, n)
        effect = gate.conj().T @ read @ gate
        untouched.append(clock.a.mean(rho, effect))
        other = np.eye(len(x)) - x
        dephased.append(clock.a.mean(rho, x @ effect @ x + other @ effect @ other))
    return dict(
        ports=rates,
        marked=[marked, marked],
        repeat_16=untouched,
        marked_repeat_16=dephased,
    )


def run():
    paths = [clock.c.OUT, clock.OUT, echo.OUT]
    source, train, comparison = (json.loads(path.read_bytes()) for path in paths)
    assert (
        train["source"]
        == source["source"]
        == comparison["source"]
        == clock.a.check_chart()
    )
    assert train["patch_charge_sha256"] == sha256(paths[0].read_bytes()).hexdigest()
    visits = clock.a.layer_matrices()
    f, _, x, y = clock.d.setup(visits)
    branches = list(clock.d.branches(f))
    s = source["reference"]["pair_slope"]
    a, b = visits
    out = {}
    for name in ("reference", "equal_channels", "same_pairs"):
        rho = sum(w * r for w, r in zip(source[name]["weights"], branches, strict=True))
        rows = []
        for h in (np.eye(len(x)), a):
            rows.append(records(h @ rho @ h.conj().T, x, y, a, b))
        earlier = train["trials"][name]["readings"][0]["end_mid_by_wait_visit"][1]
        before = earlier[0] - earlier[1]
        d = [row["ports"][0] - row["ports"][1] for row in rows]
        out[name] = dict(
            prior_repeat_difference=before,
            before_A_B=rows,
            fixed_modular_current=[2 * s * s * i for i in d],
        )
    return dict(
        source=source["source"],
        inputs={path.name: sha256(path.read_bytes()).hexdigest() for path in paths},
        fixed_s=s,
        trials=out,
        identified_spacetime_flux=None,
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, allow_nan=False))
