"""Read the two field sectors from one pair of local terminal signs."""

import json
from hashlib import sha256
from pathlib import Path

import numpy as np

from ..row_26 import response_ranges as r
from . import ten_rays as rays

OUT = Path(__file__).with_suffix(".json")
MANIFEST = OUT.parent.parent / "slice202/receipts/level202-r13952/manifest.json"
# Number of continuing records. Read immediately before the next active turn.
STOPS = {"02": (2, 6, 12, 14, 18, 20, 28, 30), "45": (4, 14, 16, 22, 60, 62, 78, 90)}
TESTS = {"02": (4, 8, 10, 16), "45": (2, 6, 8, 10), "24": (3, 5, 7, 9)}
PILOTS = np.stack(
    [r.Q @ x @ r.Q.T / 2 for x in [r.PAULI[0], *(r.PAULI[0] + r.PAULI[1:])]]
)


def taps(key, field, horizon=90):
    """Click if the two homes are neutral and have odd exchange sign."""
    _, sector, gates, lower, basis = r.md.second.apparatus(key, field)
    data = {k: {} for k in TESTS}
    vectors = basis[:, 1:]
    for n in range(1, horizon + 1):
        vectors = gates[(n - 1) % 2] @ vectors
        for name in data:
            a, b = map(int, name)
            k = sector.edges.index((a, b))
            if k not in sector.layers[n % 2]:
                continue
            odd = (vectors - vectors[sector.swaps[k]]) / 2
            keep = (lower[:, a] == 0) & (lower[:, b] == 0)
            data[name][n] = odd[keep].conj().T @ odd[keep]
    return data


def prob(effect, launch):
    return float(np.trace(effect @ launch).real)


def calibrate(effect):
    rates = np.array([prob(effect, p) for p in PILOTS])
    return np.r_[rates[0], rates[1:] - rates[0]]


def calibration(data, name, stops):
    return np.array(
        [np.concatenate([calibrate(d[name][n]) for d in data]) for n in stops]
    )


def rates(data, name, stops, arms):
    """Each launch is a pair of subnormalized matrices, with total trace one."""
    return np.array(
        [
            sum(prob(d[name][n], x) for x, d in zip(arms, data, strict=True))
            for n in stops
        ]
    )


def examples():
    # Different priors and correlated phases, not just a factored field label.
    twins = [r.Q @ (np.eye(2) + s * 0.6 * r.Y) @ r.Q.T / 2 for s in (1, -1)]
    cases = {
        "cross": (0.5 * twins[0], 0.5 * twins[1]),
        "reverse": (0.5 * twins[1], 0.5 * twins[0]),
        "unpaired": (0.25 * sum(twins), 0.25 * sum(twins)),
        "blank_left": (0.3 * r.pure(r.S), 0.7 * r.ARMS["phase"]),
    }
    for i, (name, rho) in enumerate(r.ARMS.items()):
        cases[name] = (
            0.4 * rho,
            0.6 * rays.prepare(rays.ANCHOR + 0.2 * rays.probes()[i]),
        )
    return cases


def observe(data, name):
    stops = STOPS[name]
    bank = calibration(data, name, stops)
    inverse = np.linalg.inv(bank)
    total = inverse[:4] + inverse[4:]
    weights = total[0]
    if np.min(weights) <= 0:
        raise ArithmeticError("positive mixture required")
    held = calibration(data, name, TESTS[name])
    trials = {}
    for label, arms in examples().items():
        counts = rates(data, name, stops, arms)
        x = inverse @ counts
        target = rates(data, name, TESTS[name], arms)
        trials[label] = dict(
            rates=counts.tolist(),
            split=x.tolist(),
            total=(total @ counts).tolist(),
            held=target.tolist(),
            prediction=(held @ x).tolist(),
        )
    return dict(
        writes=list(stops),
        columns=bank.tolist(),
        minimum_singular=float(np.linalg.svd(bank, compute_uv=False)[-1]),
        inverse_infinity=float(np.linalg.norm(inverse, np.inf)),
        total_infinity=float(np.linalg.norm(total, np.inf)),
        mass_weights=weights.tolist(),
        mass_divisor=float(sum(weights)),
        held_writes=list(TESTS[name]),
        trials=trials,
    )


def short(data):
    out = {}
    for field, d in zip(r.v.FIELDS, data, strict=True):
        c = calibration([d], "24", TESTS["24"])
        area = c[:, 0] ** 2 - np.sum(c[:, 1:] ** 2, axis=1)
        out[str(field)] = dict(
            writes=list(TESTS["24"]),
            columns=c.tolist(),
            determinant=area.tolist(),
            normalized=(area / c[:, 0] ** 2).tolist(),
            inverse_infinity=float(np.linalg.norm(np.linalg.inv(c), np.inf)),
        )
    return out


def report():
    digest = sha256(MANIFEST.read_bytes()).hexdigest()
    if digest != r.v.o.ci.g.PIN or tuple(r.v.FIELDS) != (0, -1):
        raise ValueError("wrong slice or fields")
    key, homes = r.v.find(r.md.GROUP)
    data = [taps(key, f) for f in r.v.FIELDS]
    return dict(
        group=r.md.GROUP,
        homes=homes.tolist(),
        manifest_sha256=digest,
        scope="Prepared releases, field hidden on each fresh launch, one pair at a time",
        fields=list(r.v.FIELDS),
        pairs={s: observe(data, s) for s in STOPS},
        third=short(data),
        measured_proper_geometry=None,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
