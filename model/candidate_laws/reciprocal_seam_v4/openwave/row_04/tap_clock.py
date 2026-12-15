"""A single bare receiver compares a compact pair and separated marks."""

from pathlib import Path
from itertools import chain
from hashlib import sha256
import json
import os

import numpy as np

from ..rest_reference import passage as p
from ..rest_reference import step


TAP = 154
EXTRA = 13
RADIUS = 100
SETTINGS = (1, 2)


def chart():
    return json.loads(Path(step.__file__).with_suffix(".json").read_bytes())


def history(word, tap):
    """Backwards gate order at every touched site, no state assumptions."""
    live = {tap}
    visits = [[] for _ in range(p.N)]
    for j in reversed(list(word)):
        if j in live or j + 1 in live:
            live.update((j, j + 1))
            visits[j].append(j)
            visits[j + 1].append(j)
    return visits


def alignment(c):
    """Same gate word at one detector, up to disjoint swaps."""
    rank = np.array(c["priorities"])
    layers = c["layers"]
    steps = len(layers)
    natural = list(chain.from_iterable(layers))
    order = list(map(int, np.argsort(rank, kind="stable")))
    for j in range(p.N):
        assert [i for i in natural if i in (j - 1, j)] == [
            i for i in order if i in (j - 1, j)
        ]
    h = np.r_[0, np.cumsum(np.sign(np.diff(rank)))]
    prefix = [
        list(map(int, np.flatnonzero((h <= r) & ((h - r) % 2 == 0))))
        for r in range(int(h.min()), 2 * int(np.ceil(h.max() / 2)))
    ]
    goal = history(chain.from_iterable(prefix), TAP)
    matches = [
        k
        for k in range(5 * steps + 1)
        if history(chain.from_iterable(layers[i % steps] for i in range(k)), TAP)
        == goal
    ]
    assert min(matches) == EXTRA
    return prefix, dict(
        earliest=EXTRA,
        equivalent=matches,
        contacts=sum(map(len, goal)) // 2,
        at_receiver=len(goal[TAP]),
    )


def setting(r):
    d = {1: 0.5, 2: 1 / np.sqrt(14)}[r]
    ds = np.array([d, 0.5 / d])
    gap = -np.diff(2 * np.arctan(0.5 / ds**2)).item()
    sweeps = round((TAP - p.PROBE) * sum(ds) / 2)
    assert abs(gap - r * 2 * np.arctan(0.75)) < 1e-12
    return ds, sweeps, float(gap)


def probe(ds):
    return np.stack([p.spin(1, 0.5 + d, p.PROBE)[1].sum(1) for d in ds], axis=1)


def rates(columns, at_tap):
    """Apply the four coherent launch settings by linearity."""
    total = columns.conj().T @ columns
    hit = at_tap.conj().T @ at_tap

    def ask(form, z):
        v = np.array([1, z])
        return float((v.conj() @ form @ v).real)

    norms = [ask(total, z) for z in p.PHASES]
    return dict(
        norms=norms,
        upper=[ask(hit, z) / k for z, k in zip(p.PHASES, norms, strict=True)],
    )


def decode(row):
    return (p.PHASES.conj() * row["norms"]) @ np.array(row["upper"]) / 4


def baseline(row):
    return np.dot(row["norms"], row["upper"]) / 4


def visibility_error(d, error):
    assert np.all(d > 2 * error)
    return 6 * error / (d - 2 * error)


def experiment(r, target, ldc=None):
    ds, sweeps, _ = setting(r)
    src = probe(ds)
    n = {"empty": 0, "one": 1, "pair": 2, "split": 2}[target]
    if n:
        body = (
            p.separated() if target == "split" else p.spin(n, 0.5, p.TARGET)[1].sum(1)
        )
        x, y, *_ = p.join(n)
        src = src[x] * body[y, None]
        del x, y, _
    scale = np.linalg.norm(src, axis=0)
    src /= scale
    addresses = p.indices() if n == 2 else p.coordinates(n + 1)
    mask = np.logical_or.reduce([a == TAP for a in addresses])
    dest = np.stack(
        [p.flight(src[:, k], n + 1, sweeps, ldc)[mask] for k in (0, 1)], axis=1
    )
    return dict(**rates(src, dest), ordered_weight=(scale**2).tolist())


def blank_tape(c, r, ordered=False):
    """Free probe, optionally with the ordered target in an inert register."""
    ds, sweeps, _ = setting(r)
    prefix, _ = alignment(c)
    layers = c["layers"]
    stop = len(layers) * sweeps + EXTRA
    x = probe(ds)[:, None, :]
    if ordered:
        body = p.spin(2, 0.5, p.TARGET)[1].sum(1)
        j = p.coordinates(2)[0]
        mass = np.bincount(j, weights=abs(body) ** 2, minlength=p.N)
        keep = np.arange(p.N)[:, None] < np.arange(p.N)
        x = x * (np.sqrt(mass) * keep)[:, :, None]
    scale = np.linalg.norm(x.reshape(-1, 2), axis=0)
    launch = (x / scale).reshape(-1, 2)
    v = launch.reshape(p.N, -1)
    for bonds in reversed(prefix):
        v = step.visit(v, bonds, 0, -step.G)
    values = []
    for i in range(stop + RADIUS):
        v = step.visit(v, layers[i % len(layers)], 0, step.G)
        if i + 1 >= stop - RADIUS:
            values.append(v[TAP].copy().reshape(-1, 2))
    return launch, np.array(values), scale**2


def blank_history(c, r):
    _, tape, _ = blank_tape(c, r)
    return tape[:, 0, 0].conj() * tape[:, 0, 1]


def predict(n, r=1):
    ds, _, _ = setting(r)
    a, b = p.phase(n, ds)
    return float(np.angle(b / a))


def comparison(c, runs, ordered, error=1e-4):
    shift_errors = []
    changes, margins, taps, minima = [], [], [], []
    for trial in runs:
        r = trial["multiple"]
        pair = decode(trial["pair"])
        d = baseline(trial["pair"])
        launch, tape, weights = blank_tape(c, r, ordered)
        free = np.sum(tape[:, :, 0].conj() * tape[:, :, 1], axis=1)
        total = np.sum(abs(tape) ** 2, axis=(1, 2))
        centre = rates(launch, tape[RADIUS])
        ref = trial["pair" if ordered else "empty"]
        assert np.max(abs(weights - ref["ordered_weight"])) < 1e-11
        assert np.max(abs(np.array(centre["norms"]) - ref["norms"])) < 1e-11
        if not ordered:
            assert abs(free[RADIUS] - decode(ref)) < 1e-12
        assert np.all(abs(free) > 0)
        shift_errors.append(abs(np.angle(pair / free)))
        change = abs(2 * abs(pair) / d - 2 * abs(free) / total)
        changes.append(change)
        margins.append(
            change - visibility_error(total, error) - visibility_error(d, error)
        )
        taps.append(
            dict(
                pair_visibility=float(2 * abs(pair) / d),
                blank_visibility=float(2 * abs(free[RADIUS]) / total[RADIUS]),
                blank=centre,
                phase=float(np.angle(pair / free[RADIUS])),
                closest_phase_error=float(min(shift_errors[-1])),
            )
        )
        minima.append(float(min(abs(free))))
    worst = np.max(shift_errors, axis=0)
    return dict(
        minimum_max_angle=float(min(worst)),
        smallest_blank_contrast=minima,
        taps=taps,
        minimum_max_visibility=float(np.min(np.max(changes, axis=0))),
        rate_error=error,
        visibility_margin=float(np.min(np.max(margins, axis=0))),
    )


def summary(c, runs):
    angles = [trial["angles"]["pair"] for trial in runs]
    return dict(
        pair_angles=angles,
        double_difference=float(np.angle(np.exp(1j * (angles[1] - 2 * angles[0])))),
        **comparison(c, runs, ordered=False),
        stored_target=comparison(c, runs, ordered=True, error=1e-6),
    )


def read(mounted=False):
    c = chart()
    wire = step.wire(mounted)
    assert all(
        c[k] == wire[k]
        for k in ("holders", "layers", "priorities", "seed", "manifest_sha256")
    )
    _, stopping = alignment(c)
    runs = []
    for r in SETTINGS:
        ds, sweeps, gap = setting(r)
        targets = ["empty", "pair", "split", "one"] if r == 1 else ["empty", "pair"]
        trials = {kind: experiment(r, kind, os.getenv("LDC_ROOT")) for kind in targets}
        angles = {
            kind: float(np.angle(decode(row) / decode(trials["empty"])))
            for kind, row in trials.items()
        }
        runs.append(
            dict(
                multiple=r,
                parameters=ds.tolist(),
                gap=gap,
                stop=len(c["layers"]) * sweeps + EXTRA,
                **trials,
                angles=angles,
            )
        )
    path = Path(p.__file__).with_suffix(".json")
    ref = json.loads(path.read_bytes())
    assert ref["manifest_sha256"] == c["manifest_sha256"]
    return dict(
        release=c["release"],
        level=c["level"],
        seed=c["seed"],
        manifest_sha256=c["manifest_sha256"],
        receiver=c["holders"][TAP],
        stopping=stopping,
        trials=runs,
        **summary(c, runs),
        predictions=dict(
            one=predict(1),
            pair=predict(2),
            three=predict(3),
            split=2 * predict(1),
            second=predict(2, 2),
            line=float(4 * np.arctan(0.5)),
        ),
        independent_clock=ref["clock"]["angle"],
        passage_sha256=sha256(path.read_bytes()).hexdigest(),
    )


if __name__ == "__main__":
    p.cli(read, __file__)
