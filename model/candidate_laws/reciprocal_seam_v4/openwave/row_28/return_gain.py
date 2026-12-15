"""Three directional readings and a centred weight from one type of terminal sign."""

import json
from collections import Counter
from itertools import combinations, permutations
from pathlib import Path

import numpy as np

from . import ten_rays as t
from ..row_26 import return_frame as rf
from ..rest_reference.eligible import require

r = t.r
OUT = Path(__file__).with_suffix(".json")
# (n_x / sqrt(3), n_y / sqrt(3), n_z) multiplied by 64.
EARLY = ((0, 0, 64), (-32, -16, 16), (0, -32, -32), (-16, 32, 16))
LATE = (EARLY[0], EARLY[2], EARLY[3], (12, 24, -44))
SCALE = np.sqrt([3, 3, 1])
ERROR = 1e-6
NORM = 320
PERMUTATIONS = tuple(permutations(range(3)))


def design(axes):
    return np.column_stack([np.ones(len(axes)), np.asarray(axes) * SCALE / 64])


def flight(key, field):
    """Map complete first-return records to the terminal projection on the launch."""
    u, lower, launch, _ = rf.apparatus(key, field)
    flags = rf.labels(lower, "full")
    start = int(flags[launch[:, 0].argmax()])
    require(start == 50, "initial mask")
    blocks = {int(i): np.eye(60)[:, flags == i] for i in np.unique(flags)}
    blocks[start] = launch
    moves = {}
    for i, a in blocks.items():
        moves[i] = {}
        for j, b in blocks.items():
            w = b.T @ u @ a
            gram = w.conj().T @ w
            p = np.trace(gram).real / 3
            require(np.max(abs(gram - p * r.EYE)) < 1e-11, "neutral independence")
            if p > 1e-20:
                moves[i][j] = w
    done = {}
    paths = {(): r.EYE}
    for _ in range(4):
        new = {}
        for path, x in paths.items():
            last = path[-1] if path else start
            for dest, w in moves[last].items():
                h = (*path, dest)
                a = w @ x
                if dest == start:
                    p = float(np.trace(a.conj().T @ a).real / 3)
                    odd = r.pure(a.conj().T @ r.Q[:, 0])
                    require(abs(odd @ r.S) < 1e-12, "uniform slot")
                    c = r.coordinates(r.Q.T @ odd @ r.Q) / p
                    axis = tuple(np.rint(64 * c[1:] / SCALE).astype(int).tolist())
                    require(abs(c - design([axis])[0]) < 1e-9, "axis quantization")
                    done[h] = (axis, p, odd)
                else:
                    new[h] = a
        paths = new
    tail = sum(x.conj().T @ x for x in paths.values())
    remain = 1 - sum(p for _, p, _ in done.values())
    require(abs(tail - remain * r.EYE) < 1e-10, "all outcomes")
    return done


def compress(done, stop):
    groups = {}
    for h, (axis, p, odd) in done.items():
        if len(h) <= stop:
            weight, effect = groups.get(axis, (0.0, np.zeros_like(odd)))
            groups[axis] = (weight + p, effect + odd)
    return groups


def read(groups, axes, rho):
    """First column is the probability of the record class, second that of class and odd."""
    return np.array([[groups[i][0], np.trace(groups[i][1] @ rho).real] for i in axes])


def invert(axes, data):
    counts, odd = data.T
    require(counts > 0, "calibration")
    return np.linalg.solve(design(axes), 2 * odd / counts)


def comparison(key, f):
    done = flight(key, f)
    first = compress(done, 3)
    last = compress(done, 4)
    groups = [compress(done, i) for i in range(1, 5)]
    rank = [int(np.linalg.matrix_rank(design(list(g)))) for g in groups]
    require(rank == [1, 2, 4, 4], "information")
    full = sum(z for _, z in last.values())
    baseline = sum(p for p, _ in last.values())
    raw = np.linalg.eigvalsh(r.Q.T @ full @ r.Q) / baseline
    rates = np.array([last[i][0] for i in LATE])
    inverse = np.linalg.inv(design(LATE))
    # One fixed nonnegative score on class and odd, zero on every other record.
    score = 2 * inverse[0] / rates / NORM
    require((score > 0) & (score < 1), "binary score")
    loss = np.abs(inverse) @ (4 * ERROR / (rates - ERROR))
    require(max(loss) < 0.01, "target accuracy")
    clocks = r.md.response(key, f)
    _, held = r.read(key, f)
    launches = dict(r.ARMS)
    launches["uniform"] = r.pure(r.S)
    launches["anchor"] = t.prepare(t.ANCHOR)
    for j, u in enumerate(t.probes()):
        for sign in (1, -1):
            launches[f"probe{j}_{sign}"] = t.prepare(t.ANCHOR + sign * t.STEP * u)
    details = {}
    directions = {}
    for label, rho in launches.items():
        early = read(first, EARLY, rho)
        now = read(last, LATE, rho)
        x = invert(EARLY, early)
        y = invert(LATE, now)
        weight = NORM * score @ now[:, 1]
        require(max(abs(y - x)) < 1e-11 and abs(weight - x[0]) < 1e-11, "one release")
        truth = held[label] if label in held else r.Q.T @ rho @ r.Q
        require(max(abs(r.coordinates(truth) - x)) < 1e-9, "independent coordinates")
        for name in ("D", "delayed"):
            meter = clocks[name]
            avg = np.trace(meter).real / 2
            arms = [rho[np.ix_(perm, perm)] for perm in PERMUTATIONS]
            total = np.mean([np.trace(meter @ state).real for state in arms])
            require(abs(total - avg * weight) < 1e-10, "independent average")
        details[label] = dict(
            early_joint_odd=np.round(early[:, 1], 12).tolist(),
            late_joint_odd=np.round(now[:, 1], 12).tolist(),
            coordinates=np.round(y, 10).tolist(),
            centred=np.round(weight, 10).item(),
        )
        directions[label] = y
    pairs = 0
    for left, right in combinations(held, 2):
        a, b = directions[left], directions[right]
        z = t.separation(launches[left], launches[right])
        require(abs(t.ap.square(a - b) - z) < 1e-10, "two-copy separation")
        pairs += 1
    # Centred gain A=m. No field comparator supplied.
    reference = directions["anchor"]
    waves = []
    for j, u in enumerate(t.probes()):
        row = []
        for sign in (1, -1):
            y = directions[f"probe{j}_{sign}"]
            d = t.ap.square(y - reference)
            row.append(reference[0] * y[0] / d)
        waves.append(row)
    g, grad, k, e = t.invert(waves)
    require(
        np.max(abs(g - 4 * t.ap.ETA)) < 1e-9 and abs(k - 1) < 1e-9 and e < 1e-9,
        "centred metric",
    )
    return dict(
        returns_by_sweep=sorted(Counter(map(len, done)).items()),
        axis_counts=[len(z) for z in groups],
        rank=rank,
        first_match_by_four=round(baseline, 10),
        raw_conditional_odd_extrema=np.round(raw, 10).tolist(),
        early_rates=np.round([first[a][0] for a in EARLY], 12).tolist(),
        late_rates=np.round(rates, 12).tolist(),
        binary_score=np.round(score, 10).tolist(),
        coordinate_error_bound=np.round(loss, 9).tolist(),
        launch_comparisons=details,
        independent_pairs=pairs,
        centred_action_scales={
            name: round(float(clocks[name].trace().real / 2), 10)
            for name in ("D", "delayed")
        },
        conditional_metric=np.round(g.diagonal(), 9).tolist(),
        conditional_slope=np.round(grad, 9).tolist(),
        independent_field_covariance=None,
    )


def report():
    key, homes = r.v.find(r.md.GROUP)
    return dict(
        group=r.md.GROUP,
        manifest_sha256=r.v.o.ci.g.PIN,
        homes=homes.tolist(),
        early_axes=EARLY,
        late_axes=LATE,
        tolerance=ERROR,
        normalization=NORM,
        fields={str(f): comparison(key, f) for f in r.v.FIELDS},
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
