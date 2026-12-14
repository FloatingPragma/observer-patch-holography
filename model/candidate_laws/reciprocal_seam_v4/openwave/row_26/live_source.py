"""Two simultaneous repeats predict three regional modular readings on a live path."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from . import overlap_reference as o
from . import shared_relays

OUT = Path(__file__).with_suffix(".json")
UNIT = 10**10


def repeat_effect(right):
    """Measure the requested holder before and after a visit in a random basis."""
    ident = np.eye(3)
    gate = np.eye(9) - (1 + 1j) * o.patch.a.ODD
    effect = np.zeros((9, 9), complex)
    for ray in o.patch.d.v.settings():
        h = np.kron(ident, ray) if right else np.kron(ray, ident)
        yes = h @ gate @ h
        effect += yes.conj().T @ yes / 4
    return effect


def repeats(rho, layers):
    """Each stop in each triple uses fresh, previously unmeasured copies."""
    both = [repeat_effect(side) for side in (False, True)]
    result = []
    for step in range(3):
        row = []
        for center in (1, 2, 3):
            edge = center - ((center - step) % 2)
            part = o.region(rho, edge, 2)
            row.append(o.patch.a.mean(part, both[center - edge]))
        result.append(row)
        gate = layers[step % 2]
        rho = gate @ rho @ gate.conj().T
    return np.array(result).T


def branch_meter(rho):
    """Measure three branch populations of each triple on fresh launch copies."""
    f = o.patch.d.setup(o.patch.a.layer_matrices())[0]
    banks = list(o.patch.d.branches(f))
    reverse = np.arange(27).reshape((3,) * 3).T.ravel()
    result = []
    for i in range(3):
        r = o.region(rho, i, 3)
        if i != 1:
            r = r[np.ix_(reverse, reverse)]
        result.append([o.patch.a.mean(r, h) for h in banks] * o.patch.RANKS)
    return np.array(result)


def inputs():
    (ref, uniform, other), layers = o.model()
    f = layers[1] @ layers[0]
    square = f @ f
    trial = o.mean_plane() @ (np.eye(243) + (square + square.conj().T) / 2)
    unsteady = o.mean_plane() @ (np.eye(243) - o.swaps(3)(1, 2))
    return {
        "reference": ref,
        "one_percent": 0.99 * ref + 0.01 * uniform,
        "uniform": uniform,
        "second_harmonic": trial / np.trace(trial),
        "odd_second_link": unsteady / np.trace(unsteady),
        "same_triples": other,
    }, layers


def predict(r):
    x, y = 3 - 4 * r[[0, 2], 0]
    return np.array([4 * x + 3 * y, x + 6 * y, 4 * x + 3 * y]) / 7


def encode(a):
    return np.rint(UNIT * a).astype(int).tolist()


def whole_meter(ref):
    """Extra receiver resolving the spectral projectors of the supplied reference."""
    val, vec = np.linalg.eigh(ref)
    keep = val > 1e-12
    assert sum(keep) == 192 and min(val[keep]) > 0.00015
    basis = vec[:, keep]
    return (basis * (-np.log(val[keep]))) @ basis.conj().T


def read():
    paths = []
    for level in (1, 4):
        row = shared_relays.preparation(level)
        a, b, c, d = row["priorities"]
        assert a < b > c < d
        paths.append(
            {
                k: row[k]
                for k in (
                    "level",
                    "manifest_sha256",
                    "archive_sha256",
                    "holders",
                    "priorities",
                    "field",
                )
            }
        )
    states, layers = inputs()
    ref = states["reference"]
    meter = whole_meter(ref)
    trials = {}
    for name, rho in states.items():
        r = repeats(rho, layers)
        p = branch_meter(rho)
        q = p @ o.patch.SPECTRUM
        if name not in ("same_triples", "odd_second_link"):
            np.testing.assert_allclose(q, predict(r), rtol=0, atol=1e-13)
        trials[name] = dict(
            repeats=encode(r),
            launch_branches=encode(p),
            measured=encode(q),
            isolated_formula=encode((3 - 4 * r) @ o.patch.d.WEIGHTS),
            active_radians_per_count=encode(
                (np.pi / 4) * (3 - 4 * r[[0, 2], :2]).sum()
            ),
            whole_entropy_slope=encode(o.patch.a.mean(rho - ref, meter)),
            two_repeats=encode(predict(r)),
        )
    return dict(
        paths=paths,
        overlap_sha256=sha256(o.OUT.read_bytes()).hexdigest(),
        counts=[0, 1, 2],
        unit=UNIT,
        trials=trials,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
