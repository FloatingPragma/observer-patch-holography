"""Compare two energies from the same charge counts, then test a retimed clock."""

from hashlib import sha256
import json
from math import log, sqrt

import numpy as np

from ....research.free_records.box import cli
from ...rest_reference import charge_energy as charge
from .catalogue import ARMS

N = 2**36
SEED = 1442341204
LAGS = (2, 6)
INPUTS = ("rest_reference/charge_energy.json", "rest_reference/beat.json",
          "consensus/three_way.json", "slice202/long_13952.json", "consensus/lapse.json")


def effects(sector):
    """The first question is made after a blind wait. Keep all misses."""
    obs = list(charge.histories(sector)[1:])
    yes = obs[0]
    for lag in LAGS:
        u = np.column_stack([sector.evolve(lag, v) for v in np.eye(6)])
        gate = yes @ u @ yes
        obs.append(gate.conj().T @ gate)
    sweep = np.column_stack([sector.evolve(2, v) for v in np.eye(6)])
    obs = np.array(obs)
    avg = np.zeros_like(obs)
    for weight in charge.lapse.blind()[::-1]:
        avg = sweep.conj().T @ avg @ sweep + weight * obs
    return avg


def collect(sector, rng):
    obs = effects(sector)
    a = sector.launch()
    b = np.eye(6)[sector.words.index(tuple(np.roll(sector.initial, 1)))]
    result = {}
    for key, x in zip(ARMS, (a, (a+1j*b)/sqrt(2), (a-1j*b)/sqrt(2)), strict=True):
        rates = charge.diagonal(obs, x[:, None]).ravel()
        result[key] = [int(rng.binomial(N, round(float(p), 10))) for p in rates]
    return result


def clocks(ref, lines):
    """Linear rows use one population estimate. All prices are per sweep."""
    inv = np.linalg.inv(np.vstack([np.ones(6), ref["response"][:5]]))
    phase = np.array(lines["even_phase"] + lines["odd_phase"])
    duration = 2*np.array(ref["duration_per_count"])
    phase -= min(phase)
    duration -= min(duration)
    contrast = np.vstack([phase, duration, duration-phase]) @ inv
    gain = np.linalg.norm(contrast[:, 1:], ord=1, axis=1)
    # Charge readings, errors on the calibrated line prices and roundoff.
    radii = gain*charge.BUDGET + 1e-9
    radii[1:] += 4*ref["duration_radius"]
    return contrast, radii


def estimate(counts, rows):
    """Only attempt counts and the calibration enter. Use joint frequencies."""
    if len(counts) != 8 or any(type(n) is not int or not 0 <= n <= N for n in counts):
        raise ValueError("Invalid charge banks")
    y = np.r_[1., np.asarray(counts)/N]
    return rows @ y[:6]


def read(mounted=False):
    if mounted:
        raise ValueError("Uses the deposited calibration")
    files = {f: (charge.ROOT / f).read_bytes() for f in INPUTS}
    hashes = {f: sha256(v).hexdigest() for f, v in files.items()}
    meter, lines, signs, source, _ = map(json.loads, files.values())
    pin = source["manifest_sha256"]
    assert all(r["manifest_sha256"] == pin for r in (meter, lines, signs))
    assert all(hashes[f] == h for f, h in meter["inputs"].items())
    assert tuple(meter["rates"]) == ("yes", "yes_yes_7", "no_yes_7", "no_yes_8", "no_yes_9")
    assert charge.ERROR == meter["per_rate_error"]
    names = [*meter["rates"], "no_yes_5", *[f"yes_yes_{n}" for n in LAGS]]
    banks = len(names)*len(ARMS)*len(source["panels"])
    assert banks == 288 and sqrt(log(2*banks/.01)/(2*N))+1e-9 < charge.ERROR
    rng = np.random.default_rng(SEED)
    panels = {}
    for key, panel in sorted(source["panels"].items()):
        ref = meter["panels"][key]
        assert all(panel[k] == v for k, v in ref["setting"].items())
        s, _ = charge.launch_floor.setup(panel)
        counts = collect(s, rng)
        rows, radius = clocks(ref, lines["panels"][key])
        trials = {}
        for arm, bank in counts.items():
            prices = estimate(bank, rows)
            # Only now open the published coherent-port comparison.
            lo, hi = signs["panels"][key][arm]["sweep_excess"]
            assert lo-radius[0] <= prices[0] <= hi+radius[0]
            trials[arm] = dict(yes=bank, prices=prices.tolist())
        panels[key] = dict(radius=radius.tolist(), trials=trials)
    return dict(release=meter["release"], run=meter["run"], manifest_sha256=pin,
                inputs=hashes, seed=SEED, trials_per_bank=N, rates=names,
                prices_per_sweep=["phase_excess", "duration_excess", "duration_minus_phase"],
                panels=panels, electron_rest_energy=None)


if __name__ == "__main__":
    cli(read, __file__)
