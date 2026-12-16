"""Read both planar distance forms and depth from paired returns.

No axis labels, smearing width or clock readings in the decoder. The
signed booking survey stays outside the fit until the frames are compared.
"""

from collections import defaultdict
import json
from pathlib import Path

import numpy as np

from . import screen_inputs as src

OUT = Path(__file__).with_suffix(".json")
TOL = 1e-12


def measurements(data):
    table = np.asarray(data["ratios"]) / data["digits"]
    z = table[:, 0] + 1j * table[:, 1]
    later = table[:, 2] + 1j * table[:, 3]
    tab = np.array(data["columns"])
    rev = np.array(data["reverse_last"])
    idx = np.array([data["ids"].index(k) for k in data["refs"]])
    return z[tab], z[rev], later[tab], later[rev], idx


def lag(pilot):
    # Positive-time branch of 1/sqrt(R_0).
    root = pilot ** (-0.5)
    if abs(root.real - 1) > 2 * TOL or root.imag <= 0:
        raise ValueError("Coincident response")
    return float(root.imag)


def moments(z, h):
    s = complex(-h * h, 2 * h)
    slope = (z**-2 - 1) / s
    b = slope.imag / s.imag
    if np.any(b <= 0):
        raise ValueError("Positive product")
    d = (slope.real - s.real * b) / (2 * b) - 1
    c2 = (1 + d) ** 2 - 1 / b
    return d, c2


def chart(first, ix):
    """Four columns. Returns coordinates and two possible transverse axes."""
    h = lag(first[ix[0], 0])
    d, c2 = moments(first, h)
    a = d[ix, :]
    if abs(a - a.T).max() > 1e-10 or abs(a.diagonal()).max() > 1e-10:
        raise ValueError("Reference exchange")
    g = (a[0, 1:, None] + a[0, None, 1:] - a[1:, 1:]) / 2
    val, axes = np.linalg.eigh(g)
    if val.min() < 1e-8:
        raise ValueError("No resolved tetrahedron")
    inv = (axes / np.sqrt(val)) @ axes.T
    x = ((d[:, :1] + g.diagonal() - d[:, 1:]) / 2) @ inv
    closure = abs((x * x).sum(axis=1) - d[:, 0]).max()
    if closure > 1e-8:
        raise ValueError("No common flat chart")

    # The five null edges fix all but H_23 in the anchor basis.
    # This is a test of a specific six-edge class, not general phase retrieval.
    i, j = np.triu_indices(4, 1)
    contrast = c2[ix[i], j]
    if abs(contrast[:5]).max() > 1e-10 or contrast[5] < 1e-8:
        raise ValueError("Six-edge separation")
    H = np.zeros((3, 3))
    H[1, 2] = H[2, 1] = np.sqrt(contrast[5]) / 2
    eig, frame = np.linalg.eigh(inv @ H @ inv)
    if max(abs(eig - np.array([-1.0, 0.0, 1.0]))) > 1e-6:
        raise ValueError("Two planar projections")
    # The null directions are the two moving endpoints. The bisectors
    # are centre and depth in some order and with independent signs.
    m, axis, p = frame.T
    transverse = np.array([p + m, p - m]) / np.sqrt(2)
    return (
        x,
        axis,
        transverse,
        dict(
            lag_per_width=h,
            gram=g.tolist(),
            half_difference=H.tolist(),
            contrast_squared=contrast.tolist(),
            relative_eigenvalues=eig.tolist(),
            max_radial_residual=float(closure),
        ),
    )


def orient(x, axis, transverse, ix, flips, h):
    """Only two flipped returns, both against the same reversed pair q."""
    origin, axial, lateral, _, q = ix
    cross, self_ = moments(flips, h)[0]
    if self_ <= 0:
        raise ValueError("No depth reference")
    zq = np.sqrt(self_) / 2
    z0 = (cross - np.sum((x[q] - x[origin]) ** 2)) / (4 * zq)
    target = zq - z0
    projections = transverse @ (x[q] - x[origin])
    candidates = np.r_[projections, -projections]
    errors = abs(candidates - target)
    if np.sum(errors < 1e-7) != 1:
        raise ValueError("Ambiguous depth")
    k = int(errors.argmin())
    normal = transverse[k % 2] * (1 if k < 2 else -1)
    side = transverse[1 - k % 2]
    # Only orient the two remaining axes. No further lengths enter.
    side = side * np.sign(side @ (x[lateral] - x[origin]))
    axis = axis * np.sign(axis @ (x[axial] - x[origin]))
    basis = np.stack([axis, side, normal])
    if abs(basis @ basis.T - np.eye(3)).max() > 1e-8:
        raise ValueError("Reference orientation")
    pos = (x - x[origin]) @ basis.T
    pos[:, 2] += z0
    if pos[:, 2].min() <= 0:
        raise ValueError("Inconsistent sighting order")
    return pos, dict(
        reference_depth=float(zq),
        origin_depth=float(z0),
        best_and_next_distance_error=np.sort(errors)[:2].tolist(),
        depth_span=[float(pos[:, 2].min()), float(pos[:, 2].max())],
    )


def predict(offset, h):
    x, y, z = np.moveaxis(offset, -1, 0)

    def one(u):
        r = x * x + u * u
        return np.sqrt((1 + r) / (complex(1, h) ** 2 + r))

    return one(y - z) * one(y + z)


def forecast(pos, ix, first, flips, later, later_flips, h):
    q = ix[-1]
    delta = pos[:, None] - pos[ix]
    mirror = pos[q] * [1, 1, -1]
    keep = np.ones(len(pos), bool)
    keep[[ix[0], q]] = False

    # Hypothesis for the held lag is exactly two pilot intervals.
    def worst(r):
        return float(abs(r).max())

    test = {
        "fifth": worst(first[:, 4] - predict(delta[:, 4], h)),
        "other_reversed": worst((flips - predict(pos - mirror, h))[keep]),
        "later": worst(later - predict(delta, 2 * h)),
        "later_reversed": worst(later_flips - predict(pos - mirror, 2 * h)),
    }
    shifted = pos + [0, 0, 0.25]
    fake = shifted[q] * [1, 1, -1]
    distance = (delta**2).sum(axis=2)
    control = {
        "one_isotropic_return_later": worst(
            later - (1 + distance) / (complex(1, 2 * h) ** 2 + distance)
        ),
        "shifted_ordinary": worst(first - predict(shifted[:, None] - shifted[ix], h)),
        "shifted_reversal": worst((flips - predict(shifted - fake, h))[keep]),
        "ignore_reversal": worst((flips - first[:, 4])[keep]),
    }
    return test, control


def marks(pos):
    x, y, z = pos.T
    return np.stack([np.column_stack([x, y - z]), np.column_stack([x, y + z])], axis=1)


def repeat(pos, pairs):
    """Recover the unordered terminal assignment using *only* repeated names."""
    planar = marks(pos)
    groups = defaultdict(list)
    for i, pair in enumerate(pairs):
        for name in pair:
            groups[name].append(i)
    # A repeated name can occupy just one common planar position. A
    # singleton is resolved if its partner has already been identified.
    solved = {}
    orphan = []
    for key, idx in groups.items():
        if len(idx) == 1:
            orphan.append(key)
            continue
        tests = planar[idx]
        error = np.linalg.norm(tests[:, :, None] - tests[0], axis=-1)
        valid = np.flatnonzero(error.min(axis=1).max(axis=0) < 1e-7)
        if len(valid) != 1:
            raise ValueError("Repeated name mismatch")
        solved[key] = int(valid[0])
    for key in orphan:
        pair = pairs[groups[key][0]]
        (other,) = (j for j in pair if j != key)
        solved[key] = 1 - solved[other]
    slots = np.array([[solved[k] for k in pair] for pair in pairs])
    if np.any(slots.sum(axis=1) != 1):
        raise ValueError("Mark crossing")
    seen = planar[np.arange(len(pairs))[:, None], slots]
    reference = {k: planar[v[0], solved[k]] for k, v in groups.items()}
    error = seen - np.array([[reference[k] for k in pair] for pair in pairs])
    return seen, dict(
        sites=len(groups),
        singleton=len(orphan),
        lower=len(groups) - sum(solved.values()),
        upper=sum(solved.values()),
        repeated_observations=2 * len(pos) - len(groups),
        worst_discrepancy=float(np.linalg.norm(error, axis=2).max()),
    )


def material(data):
    # The second home uses its signed arrivals and calibrated port counts.
    signs = np.array(data["signs"])
    if not (
        np.all(abs(signs[:, :, 2]) == 1) and np.all(signs[:, :, 2] == -signs[:, :, 3])
    ):
        raise ValueError("Electric exchange")
    to = np.where(signs[:, :, 2] > 0, signs[:, :, 0], signs[:, :, 1])
    # Terminal identities are unordered. In 270 reports the two signs arrive
    # in the opposite order from the sorted receiver names.
    arrivals = np.vstack([data["pairs"][0], np.sort(to, axis=1)])
    if not np.array_equal(arrivals, data["pairs"]):
        raise ValueError("Terminal mismatch")
    bank = np.array(data["bank"])
    gram = (1 + 1 / np.sqrt(5)) * np.eye(3) - 1 / np.sqrt(5)
    if abs(bank @ bank.T - gram).max() > 1e-10:
        raise ValueError("Port calibration")
    routes = np.array(data["routes"])
    labels = routes[:, 0]
    keys = np.searchsorted(labels, arrivals)
    if not np.array_equal(labels[keys], arrivals):
        raise ValueError("Unregistered terminal")
    return routes[keys, 1:] @ bank


def compare(data, pos, seen, ix):
    ends = material(data)
    centre = ends.mean(axis=1)
    a, b, c = ix[:3]

    def norm(x):
        return np.linalg.norm(x, axis=-1)

    def unit(x):
        return x / norm(x)

    # One length calibration and two bearings. No separation used.
    width = norm(centre[b] - centre[a]) / norm(pos[b] - pos[a])
    axis = unit(centre[b] - centre[a])
    side = centre[c] - centre[a]
    side = unit(side - axis * (axis @ side))
    expected = centre[a] + width * seen @ np.stack([axis, side])
    discrepancy = norm(ends - expected)
    distances = norm(ends[:, 0] - ends[:, 1]) / 2
    error = abs(distances - width * pos[:, 2])
    return dict(
        one_width_in_port_units=float(width),
        worst_planar_mark_error=float(discrepancy.max()),
        worst_depth_error=float(error.max()),
        least_depth_in_port_units=float(distances.min()),
        ignored_depth_error=float(distances.max()),
        quarter_width_shift_error=float(
            abs(distances - width * (pos[:, 2] + 0.25)).max()
        ),
    )


def report(data=None):
    data = src.read() if data is None else data
    first, flips, later, later_flips, ix = measurements(data)
    x, axis, transverse, fit = chart(first[:, :4], ix[:4])
    h = fit["lag_per_width"]
    pos, depth = orient(x, axis, transverse, ix, flips[ix[[0, 4]]], h)
    held, controls = forecast(pos, ix, first, flips, later, later_flips, h)
    seen, names = repeat(pos, data["pairs"])
    calibration = compare(data, pos, seen, ix)
    return {
        "source": {
            k: data[k]
            for k in (
                "release",
                "run",
                "seed",
                "manifest_sha256",
                "input_sha256",
                "domain",
                "observers",
                "refs",
            )
        },
        "extract_sha256": src.EXTRACT,
        "placements": len(pos),
        "pilot": fit,
        "exchange": depth,
        "reference_positions": pos[ix].tolist(),
        "held_max_complex_error": held,
        "controls": controls,
        "shared_marks": names,
        "electric_test": calibration,
        "scope": "Calculated paired scalar readings and a second calibrated survey of the same registered bookings. No optical lag in home writes and no gravity measurement.",
    }


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, allow_nan=False) + "\n")
