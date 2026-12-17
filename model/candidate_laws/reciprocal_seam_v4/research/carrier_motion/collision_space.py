"""Read the two collision records before opening any one-arm observations."""

import json
from fractions import Fraction as F

import numpy as np

from . import contrast_bounds as cb
from . import kinematic_inference as kin
from .filter_ranges import clock
from .registration import HERE, digest

FILE = HERE / "collision_source.json"
REFERENCES = (("E5", "F5", "F3"), ("F5", "E5", "D3"))
SHARED = ("E5", "F5", "F3")
TOL = F(1, 4096)


def tape(section, masks):
    # The final comparison is a pair with one intervening holder.
    # The two inputs need never have been measured, even for presence.
    a = np.asarray(section, dtype=np.int64)
    assert a.shape[-1] == len(masks) and a.min() >= 0
    valid = a[..., [i for i, m in enumerate(masks) if m.bit_count() == 2]].sum(axis=-1)
    assert (valid > 0).all()
    dark = a[..., masks.index(5)] + a[..., masks.index(10)]
    return dark, valid


def coordinates(probes, calibrations):
    # Construct local axes in the order first, third, second. The third
    # positive axis is fixed by the last pilot after orthogonalization.
    basis = np.linalg.cholesky((calibrations + calibrations.T) / 2)
    return np.linalg.solve(basis, probes.T).T[:, [0, 2, 1]]


def fit(tables, refs, tags):
    # Each team sees only comparisons with its own three pilots.
    cols = [tags.index(tag) for tag in refs]
    g = 1 - 16 * tables[0][:, cols] / tables[1][:, cols]
    h = 1 - 16 * tables[0][cols].T / tables[1][cols].T
    return np.stack([coordinates(b, b[cols]) for b in (g, h)])


def half_space(v):
    # The F-at-five pilot is the positive third axis in the first frame.
    x, y, z = np.moveaxis(v, -1, 0)
    r2 = 1 - np.sum(v**2, axis=-1)
    assert r2.min() > 0 and z.max() < 1
    return np.stack((x / (1 - z) - 1, y / (1 - z), np.sqrt(r2) / (1 - z)), axis=-1)


def ball(p):
    x, y, h = np.moveaxis(p, -1, 0)
    s = (x + 1) ** 2 + y**2 + h**2 + 1
    return np.stack((2 * (x + 1) / s, 2 * y / s, 1 - 2 / s), axis=-1)


def expected(left, right):
    return (1 - left @ right.T) / 16


def ranks(counts, tags, cols, transpose):
    dark, hit = counts
    if transpose:
        dark, hit = dark.T, hit.T

    def projection(i, n):
        j = tags.index(f"{i}.{n}")
        return [
            cb.ball(1 - 16 * F(int(dark[j, k]), int(hit[j, k])), 16 * TOL) for k in cols
        ]

    starts = [projection(i, 3) for i in (0, 4, 5, 6)]
    changes = [
        [b - a for a, b in zip(projection(i, 3), projection(i, 7), strict=True)]
        for i in range(4)
    ]
    return {
        "first": cb.det_box(starts).report(),
        "displacement": cb.det_box(changes).report(),
    }


def check_arrivals(points, data):
    a = kin.coefficients()
    q = kin.aperture(a, 0)
    fit = kin.infer(half_space(points), q)
    errors = {}
    for site, label in ((4, "E"), (6, "G")):
        offset, transfer = kin.presence(a, site)
        predicted = offset + fit @ transfer.T
        observed = (
            np.array([r[label] for r in data["records"]]) / data["presence_copies"]
        )
        errors[label] = float(abs(predicted - observed).max())
    return errors


def pair_distances(x):
    return np.sum((x[:, None] - x[None, :]) ** 2, axis=-1)


def clean(x):
    return np.asarray(x).round(10).tolist()


def run():
    raw = json.loads(FILE.read_bytes())
    tags = raw["settings"]
    trials = raw["trials"]
    first = tags.index("0.3")
    assert tags[first:] == [f"{i}.{n}" for i in range(9) for n in (3, 7)]
    counts = [tape(row["joint"], raw["masks"]) for row in trials]
    local = [fit(tab, refs, tags) for tab, refs in zip(counts, REFERENCES, strict=True)]
    # Only the shared pilots enter this change of frame. Use the left
    # source for the calibration and keep both sources for validation.
    shared = [tags.index(r) for r in SHARED]
    transform = np.linalg.solve(local[1][0, shared], local[0][0, shared])
    common = [local[0], local[1] @ transform]
    span = 4 * clock()
    paths = np.array([v[:, first:].reshape(2, -1, 2, 3) for v in common])
    speeds = (paths[:, :, :, 1] - paths[:, :, :, 0]) / span
    reports = []
    for i, (row, (dark, hit)) in enumerate(zip(trials, counts, strict=True)):
        # Now open the entire block that was absent from both fits.
        measured = dark[first:, first:] / hit[first:, first:]
        pred = expected(*local[i][:, first:])
        crossed = expected(*common[1 - i][:, first:])
        observed = 16 * (
            2 * measured - measured.diagonal()[:, None] - measured.diagonal()[None, :]
        )
        # Turn one incoming arm while preserving every tap occupancy.
        d, h = tape(row["turned_second"], raw["masks"])
        flipped = d / h
        control = expected(common[i][0], common[i][1] * [-1, -1, 1]).diagonal()
        target = int(np.argmax(abs(flipped[first:] - measured.diagonal())))
        choices = [tags.index(t) for t in REFERENCES[i]]
        reports.append(
            {
                "terminal": row["receivers"],
                "writes": row["writes"],
                "minimum_two_marks": float(hit.min() / raw["grid"]),
                "withheld": measured.size,
                "max_prediction_error": float(abs(pred - measured).max()),
                "max_other_team_error": float(abs(crossed - measured).max()),
                "max_squared_distance_error": float(
                    abs(pair_distances(common[i][0, first:]) - observed).max()
                ),
                "rank_L_R": [
                    ranks(counts[i], tags, choices, side) for side in (False, True)
                ],
                "control": {
                    "label": tags[first + target],
                    "ordinary": float(measured[target, target]),
                    "turned": float(flipped[first + target]),
                    "max_error": float(abs(flipped - control).max()),
                    "max_two_mark_change": float(
                        abs(h - hit.diagonal()).max() / raw["grid"]
                    ),
                },
            }
        )

    # One-arm data enter only after fixing the common frame and velocities.
    assert raw["launches_sha256"] == digest(kin.FILE)
    earlier = json.loads(kin.FILE.read_bytes())
    remote = [[check_arrivals(v, earlier) for v in team] for team in paths]
    one = HERE / "kinematic_inference.json"
    reconstructions = np.array(json.loads(one.read_bytes())["shared_positions_DF_CG_E"])
    independent = ball(reconstructions)
    recorded = counts[0][0][first:, first:] / counts[0][1][first:, first:]
    discrepancies = [
        float(abs(expected(v, v) - recorded).max())
        for v in independent.reshape(3, 18, 3)
    ]
    # The two earlier geometries predict different readings when their
    # distances are identified by just one global conversion factor.
    pts = paths[0, 0].reshape(-1, 3)
    half = half_space(pts)
    a, b = pair_distances(pts), pair_distances(half)
    pairs = [
        (tags.index(x) - first, tags.index(y) - first)
        for x, y in (("0.3", "4.3"), ("0.3", "6.3"))
    ]
    return {
        "manifest_sha256": raw["manifest_sha256"],
        "trial_sha256": digest(FILE),
        "arrival_fit_sha256": digest(one),
        "pilots": REFERENCES,
        "interval": span,
        "frame_second_to_first": clean(transform),
        "frame_orthogonality_error": float(
            abs(transform @ transform.T - np.eye(3)).max()
        ),
        "max_position_disagreement": float(abs(paths - paths[0, 0]).max()),
        "max_velocity_disagreement": float(abs(speeds - speeds[0, 0]).max()),
        "positions": clean(paths[0, 0]),
        "velocities": clean(speeds[0, 0]),
        "tolerance_on_conditional_rates": float(TOL),
        "teams": reports,
        "predicted_single_frequencies": 2
        * len(earlier["presence_writes"])
        * len(earlier["records"]),
        "single_arrival_errors": remote,
        "collision_errors_from_DF_CG_E": discrepancies,
        "max_position_error_from_DF_CG_E": clean(
            abs(independent - paths[0, 0]).max(axis=(1, 2, 3))
        ),
        "squared_ranges_ball_half_space": [[a[i, j], b[i, j]] for i, j in pairs],
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
