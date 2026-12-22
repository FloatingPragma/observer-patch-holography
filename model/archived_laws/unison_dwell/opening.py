"""Counter opening rates from two completed inboxes. No adaptive trajectory fit."""
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.optimize import brentq
from scipy.stats import chi2

from ..unison import reader
from ..unison.round_screen import geometry, law
from . import read

HERE = Path(__file__).parent
COLD, NOMINAL, HOT = .5, 1.5, .5 + 1 / (np.sqrt(2) - 1)


def coordinates(surface, gain, rate):
    """Each output has variance a + noise under a common thermal opening a."""
    g, pin = read.matrices(surface)
    k, v = np.linalg.eigh(g.T @ g + pin * np.eye(len(surface.area)))
    response = 1 + (law.H * k / 2)**2
    noise = (law.S * k / 4 + 1 / (2 * law.S)) / response
    return (rate - gain @ g) @ v / np.sqrt(response), noise


def project(log, tape):
    """Project a verified delivery. No field observation is possible at T=0."""
    loads = log["initial_loads"]
    active = 0 in loads and 2 in loads
    if active != (log["passes"] > 0) or (0 in log["final_loads"] and 2 in log["final_loads"]):
        raise ValueError("inconsistent opportunity or stop")
    if not active:
        return np.empty(0), np.empty(0)
    if np.any(tape["lab"][0]) or np.any(tape["rate"][0, :, 3]):
        raise ValueError("expected zero initial bits and no launch")
    rates = tape["rate"][:, :, 1]
    reports = {key: tape[key] for key in ("lo", "hi", "close")}
    gain = reader.verify(log, dict(reports, rate=rates))[0][0]
    return coordinates(geometry.chart(log["faces"]), gain, rates[0])


def summary(u, noise):
    """Invert the exact Gaussian pivot on a >= 0. Empty intervals are retained."""
    if not len(u):
        return dict(directions=0, variance=None, interval95=None, controls={})
    y = u**2

    def pivot(a):
        return float(np.sum(y / (a + noise)))

    def log_score(a):
        return -.5 * (np.log(a + noise).sum() + pivot(a))

    lower, upper = chi2.ppf([.025, .975], len(u))

    def invert(target):
        if pivot(0) <= target:
            return 0.
        return brentq(lambda a: pivot(a) - target, 0., 1 + y.sum()/target)

    interval = [] if pivot(0) < lower else [invert(upper), invert(lower)]
    controls = {}
    for name, a in (("cold", COLD), ("nominal", NOMINAL), ("hot", HOT)):
        q = pivot(a)
        controls[name] = dict(variance=float(a), pivot=q,
                              within95=bool(lower <= q <= upper),
                              nominal_minus_control=float(log_score(NOMINAL)-log_score(a)))
    return dict(directions=len(u), variance=float(np.mean(y-noise)),
                interval95=interval, pivot95=[float(lower), float(upper)], controls=controls)


def opportunity(homes, noise):
    """Cost of one available rate vector. An explicit rival without the floor."""
    r = (NOMINAL + noise) / (HOT + noise)
    divergence = .5 * float(np.sum(r - 1 - np.log(r)))
    # At exactly two nonsingles tilt unlike vs equal labels, keeping positions.
    equal = 1 / (1 + np.exp(-divergence))
    return dict(homes=homes, zero_write_probability=2*(6/7)**homes - (5/7)**homes,
                rate_kl_per_active_run=divergence, rival_equal_probability=float(equal),
                rival_cost_change_given_two=float(-np.log(np.cosh(divergence/2))))


def audit(root=HERE):
    manifest = json.loads((root / "manifest.json").read_bytes())
    trials, groups, costs = [], {}, {}
    for key, meta in manifest.items():
        if meta["variant"] != "Counter":
            continue
        folder = root / "records" / key
        hashes = {name: sha256((folder / name).read_bytes()).hexdigest()
                  for name in ("home.json", "pass.npz", "versions.npz")}
        if hashes != meta["files"]:
            raise ValueError(f"changed archive {key}")
        log, tape, _, receipts = read.receive(folder)
        homes = len(log["faces"])
        if (log["passes"] != meta["writes"] or log["strict_repairs"] != meta["strict"]
                or [r["receiver"] for r in receipts] != [0, homes-1]
                or any(r["active_sha256"] != meta["active_sha256"] for r in receipts)):
            raise ValueError(f"unverified delivery {key}")
        u, noise = project(log, tape)
        group = f'L{log["level"]}'
        groups.setdefault(group, []).append((u, noise))
        if len(u) and group not in costs:
            costs[group] = opportunity(homes, noise)
        trials.append(dict(key=key, homes=homes, writes=log["passes"], receipts=receipts,
                           nonsingles=homes-log["initial_loads"].count(1),
                           **summary(u, noise)))
    if {k: len(v) for k,v in groups.items()} != {"L1": 4, "L2": 4}:
        raise ValueError("expected all eight Counter settlements")

    def pool(pairs):
        return summary(*(np.concatenate(x) for x in zip(*pairs)))

    return dict(trials=trials, by_level={k: pool(v) for k,v in groups.items()},
                pooled=pool(sum(groups.values(), [])), opportunity=costs,
                scope="Counter first active rate only, conditional on the load path. "
                      "Log scores in nats. No observation at zero writes.")


if __name__ == "__main__":
    report = audit()
    Path(__file__).with_suffix(".json").write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
    print(report["pooled"])
