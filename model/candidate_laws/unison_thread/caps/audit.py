"""Independent check of the original 60 full settlements.

The opening generator is replayed only as a custody check. No draw or seed
enters the detector reader. Paired arithmetic checks have common noise.
The loop score uses the flip arm's actual rate alone against two forecasts.
The home 11 comparison was selected after reading the original outcomes.
"""

from dataclasses import dataclass
from itertools import combinations
import json
from pathlib import Path
import sys

import numpy as np
from scipy.linalg import expm

from ...chime import ports, sphere
from ...unison_loom import reader
from ...unison_spindle.law import G
from .. import law, run
from . import prepare

HELD = range(1581001, 1581009)
FREE = range(1581101, 1581105)
ARMS = ("pp", "pm", "mp", "mm", "flip")
ROOT = Path(__file__).parent / "records"


@dataclass
class Sample:
    head: dict
    tape: dict
    words: np.ndarray
    gain: np.ndarray
    swap: np.ndarray
    loads: np.ndarray
    signs: np.ndarray
    slots: np.ndarray


def geometry():
    faces = np.asarray(sphere.sphere(1))
    sides = {}
    for h, face in enumerate(faces):
        for edge in combinations(face, 2):
            sides.setdefault(tuple(sorted(edge)), []).append(h)
    pairs = np.array([sides[e] for e in sorted(sides)])
    a, b = pairs.T
    d = np.zeros((80, 120), dtype=int)
    d[a, np.arange(120)] = 1
    d[b, np.arange(120)] = -1
    caps = np.array([np.any(faces == j, axis=1) for j in (4, 7)], int)
    cut = caps @ d
    ends = pairs[cut.any(0)]
    if ends.shape != (10, 2) or len(np.unique(ends)) != 20:
        raise ValueError("unmatched cuts")
    cls = caps.sum(0)
    cls[np.setdiff1d(ends, np.flatnonzero(cls))] = 2
    w, v = np.linalg.eigh(d @ d.T)
    if not 0 < w[1] <= w[3] < w[4] or w[3] - w[1] > 1e-10:
        raise ValueError("missing dipole")
    basis = (d.T @ v[:, 1:4]) / np.sqrt(w[1:4])
    return pairs, d, cut, cls, basis @ basis.T


def visits(scores, slots, pairs):
    order = np.argsort(-scores[slots], axis=1, kind="stable")
    x, y = pairs[np.take_along_axis(slots, order, axis=1)].transpose(2, 0, 1)
    return np.where(x == np.arange(80)[:, None], y, x)


def priorities(load, close, pairs):
    a, b = pairs.T
    delta = load[a] - load[b]
    return close * delta - abs(delta) / 2


def preparation(seed, arm, sample, geometry):
    """Audit the legal conditioning, keeping private draws out of forecasts."""
    pairs, d, cut, cls, _ = geometry
    a, b = pairs.T
    rng = np.random.default_rng(seed)
    initial = np.array([0, 1, 1, 1, 1, 1, 2])[rng.integers(7, size=80)]
    if seed in HELD:
        initial.fill(1)
        initial[0], initial[1] = 2, 0
    if arm == "flip":
        f = cut.sum(0)
        f[np.flatnonzero(cut[1])[0]] *= -1
    else:
        f = sum(
            (1 if sign == "p" else -1) * r for sign, r in zip(arm, cut, strict=True)
        )
    edges = np.flatnonzero(f)
    initial[a[edges]], initial[b[edges]] = 1 - f[edges], 1 + f[edges]
    ballots = np.argsort(np.argsort(80 * cls + rng.permutation(80)))
    np.testing.assert_array_equal(initial, sample.head["initial_loads"])
    np.testing.assert_array_equal(ballots, sample.head["ballots"])
    np.testing.assert_array_equal(sample.gain[0, edges], f[edges])
    for x, y in ((a, b), (b, a)):
        np.testing.assert_array_equal(sample.tape["lab"][0, x[edges], 0], y[edges])
    if seed in HELD:
        np.testing.assert_array_equal(sample.gain[0], f)
        if len(sample.loads) not in (21, 22) or sample.gain[1:20].any():
            raise ValueError("failed hold")
        np.testing.assert_array_equal(
            sample.loads[:20], np.tile(np.r_[2, 0, np.ones(78)], (20, 1))
        )
    tape = sample.tape
    previous = None
    for k in range(len(sample.loads)):
        raw = rng.normal(size=(2, 120))
        if seed in HELD:
            hold = [(0, 1), (1, -1)]
            if k >= 20:
                hold.append((3, 1))
            for site, sign in hold:
                flip = (d[site] != 0) & ((raw[0] > raw[1]) != (d[site] * sign > 0))
                raw[:, flip] = raw[::-1, flip]
        diff = tape["lo"][k] - tape["hi"][k]
        np.testing.assert_allclose(
            diff, np.sqrt(6) * (raw[0] - raw[1]), atol=1e-12, rtol=0
        )
        np.testing.assert_array_equal(diff > 0, raw[0] > raw[1])
        rng.normal(size=(42, 4))
        if previous is not None:
            y = (tape["lo"][k] + tape["hi"][k]) / 2
            expected = np.sqrt(6) * raw.mean(0) - previous
            np.testing.assert_allclose(
                y - tape["close"][k - 1], expected, atol=1e-12, rtol=0
            )
        previous = np.sqrt(3) * rng.normal(size=120)


def delivery(src, entry, geometry, site11):
    if entry["files"] != {
        name: prepare.digest(src / name) for name in run.booking.FILES
    }:
        raise ValueError("file mismatch")
    log = json.loads((src / "home.json").read_bytes())
    if (
        log["seed"] != int(src.name.split("-")[0])
        or log["passes"] != entry["writes"]
        or log["strict_repairs"] != entry["strict"]
    ):
        raise ValueError("wrong stop")
    with np.load(src / "pass.npz") as a, np.load(src / "versions.npz") as b:
        record = log, dict(a), dict(b)
    law.audit(*record)
    head, tape, signs, left = law.deliver(*record, 0)
    other, comparison, copy, right = law.deliver(*record, 79)
    if head != other or "seed" in head or [left, right] != entry["seals"]:
        raise ValueError("bad delivery")
    for k, v in tape.items():
        np.testing.assert_array_equal(v, comparison[k], strict=True)
    np.testing.assert_array_equal(signs, copy, strict=True)
    if site11:
        local, readings, hand, seal = law.deliver(*record, 11)
        if (
            local != head
            or seal["receiver"] != 11
            or seal["active_sha256"] != left["active_sha256"]
        ):
            raise ValueError("different site 11 history")
        for k, v in tape.items():
            np.testing.assert_array_equal(v, readings[k], strict=True)
        np.testing.assert_array_equal(hand, signs, strict=True)
        head, tape, signs = local, readings, hand
    pairs, d = geometry[:2]
    a, b = pairs.T
    t = head["passes"]
    words = sphere._codes(head).reshape(80, t, 3).swapaxes(0, 1).astype(int)
    lab = tape["lab"]
    qa = words[np.arange(t)[:, None], a, (lab[:, a] == b[None, :, None]).argmax(2)]
    qb = words[np.arange(t)[:, None], b, (lab[:, b] == a[None, :, None]).argmax(2)]
    gain = qa // 3 % 3 - qa // 27
    np.testing.assert_array_equal(-gain, qb // 3 % 3 - qb // 27)
    swap = (gain != 0) & ((qa // 27 + qb // 27) % 2 == 1)
    loads = words[:, :, 2] // 3 % 3
    np.testing.assert_array_equal(
        loads, head["initial_loads"] + np.cumsum(gain @ d.T, axis=0)
    )
    ballots = head["ballots"]
    slots = np.array(
        [
            sorted(
                np.flatnonzero(d[h]),
                key=lambda k: -ballots[a[k] if h == b[k] else b[k]],
            )
            for h in range(80)
        ]
    )
    for i in range(t):
        scores = (
            priorities(loads[i - 1], tape["close"][i - 1], pairs)
            if i
            else np.zeros(120)
        )
        np.testing.assert_array_equal(visits(scores, slots, pairs), lab[i])
    return Sample(head, tape, words, gain, swap, loads, signs, slots)


def matched(u, v, pairs):
    """Compare actual swaps and replay subsequent local priorities with the kick."""
    t = min(len(u.loads), len(v.loads))
    a, b = u.tape, v.tape

    def first(mask):
        where = np.flatnonzero(mask)
        return int(where[0]) + 1 if len(where) else None

    step = first(np.any(a["lab"][:t] != b["lab"][:t], axis=(1, 2)))
    changes = (u.gain[:t] != v.gain[:t]).any(1)
    changes[0] = False
    flow = first(changes)
    movement = first((u.swap[:t] != v.swap[:t]).any(1))
    final = first((u.loads[:t] != v.loads[:t]).any(1))
    if movement != flow or final != flow:
        raise ValueError("movement, gain and load changes disagree on this sample")
    delta = v.gain[0] - u.gain[0]
    cross = first((u.swap[:t] | v.swap[:t])[:, delta != 0].any(1))
    n = flow - 1 if flow else t
    end = flow or t
    np.testing.assert_array_equal(a["lo"][:t] > a["hi"][:t], b["lo"][:t] > b["hi"][:t])
    for i in range(1, end):
        s = priorities(u.loads[i - 1], a["close"][i - 1] + delta, pairs)
        np.testing.assert_array_equal(visits(s, u.slots, pairs), b["lab"][i])
    meter = float(np.max(abs(b["close"][:n] - a["close"][:n] - delta)))
    error = float(np.max(abs(b["rate"][:end] - a["rate"][:end])))
    if max(error, meter) > 1e-7:
        raise ValueError("invariance failed")
    return (
        dict(
            visit=step,
            changed_swap_and_gain=movement,
            crossed_either=cross,
            opposite_sign=first((u.signs[:t] * v.signs[:t] < 0).any(1)),
        ),
        meter,
        error,
    )


def replay(sample, end):
    """Taylor links and independent circuit products, without hand or meter outcomes."""
    mesh = reader.layout(sample.head)
    tape = sample.tape
    turn = [
        reader.pulses(ports.H[mesh.port], (x - y) / np.sqrt(12))
        for x, y in zip(tape["lo"][:end], tape["hi"][:end], strict=True)
    ]
    links = [turn[0]]
    electric = np.zeros_like(turn[0])
    loops = []
    for k in range(end):
        trace, gradient = reader.loops_and_gradient(mesh, links[-1])
        loops.append(trace)
        electric += sample.gain[k, :, None, None] * reader.Y - reader.H * gradient
        links.append(links[-1] @ reader.drift(electric))
    return mesh.pair, turn, links, loops


def backward(sample):
    """Trace the home 11 test bra back to its own last preparation."""
    pairs, turns, links, _ = replay(sample, 7)
    edges = {tuple(p): k for k, p in enumerate(pairs)}
    dest = 11
    detector = np.array([1, 0, 0, -1j, 0]) / np.sqrt(2)
    route = []
    for k in range(6, -1, -1):
        if k < 6 and law.trigger(sample.words[k, dest]):
            break
        lab = sample.tape["lab"][k]
        s = 2
        while s >= 0:
            src = int(lab[dest, s])
            e = edges[tuple(sorted((src, dest)))]
            if sample.swap[k, e]:
                route.append([k + 1, e, src, dest])
                link = links[k][e]
                detector = detector @ (link if src < dest else link.conj().T)
                src, dest = dest, src
                s = int(np.flatnonzero(lab[dest] == src)[0])
            turn = turns[k][e]
            detector = detector @ (turn if dest < src else turn.conj().T)
            s -= 1
        detector = detector @ expm(-1j * G * np.pi / 6)
    if route != [[7, 68, 10, 11]] or not law.trigger(sample.words[6, 11]):
        raise ValueError("different incoming hand")
    p = abs((detector[0] + detector[3]) / np.sqrt(2)) ** 2
    return dict(crossing=route[0], positive=float(p), sign=int(sample.signs[6, 11]))


def loop_score(arms):
    # The shared-error difference is an arithmetic check only. The detector
    # numerator uses the flip's observation and both conditional forecasts.
    x, y = arms["pp"], arms["flip"]
    base = replay(x, 2)[3][1]
    contrast = replay(y, 2)[3][1] - base
    measured = y.tape["rate"][1]
    np.testing.assert_allclose(
        measured - x.tape["rate"][1], contrast, rtol=0, atol=1e-10
    )
    return [np.sum(contrast**2), np.sum((measured - base) * contrast)]


def summary(rows):
    d, n = np.sum(rows, axis=0)
    return dict(
        separation=float(np.sqrt(d / 3)),
        flip_z_against_pp=float(n / np.sqrt(3 * d)),
        flip_z_against_flip=float((n - d) / np.sqrt(3 * d)),
    )


def held_reading(sample, axis, projector):
    f = sample.gain[0]
    residual = f - projector @ f
    w = np.stack(
        [axis, f / np.linalg.norm(f), residual / np.linalg.norm(residual)], axis=1
    )
    tape = sample.tape
    return np.stack([tape["close"][:20], (tape["lo"][1:21] + tape["hi"][1:21]) / 2]) @ w


def report(root=ROOT):
    manifest = root / "manifest.json"
    meta = json.loads(manifest.read_bytes())
    keys = [f"{s}-{a}" for s in (*HELD, *FREE) for a in ARMS]
    if (
        any(meta[k] != v for k, v in prepare.pin().items())
        or list(meta["cases"]) != keys
    ):
        raise ValueError("different original panel")
    model = geometry()
    pairs, _, cut, _, p = model
    axis = p @ (cut[0] - cut[1])
    axis /= np.linalg.norm(axis)
    out, held, loops, checks = {}, {a: [] for a in ARMS}, [], []
    writes = 0
    for seed in (*HELD, *FREE):
        arms = {}
        for a in ARMS:
            key = f"{seed}-{a}"
            r = delivery(
                root / key,
                meta["cases"][key],
                model,
                seed == 1581103 and a in ("pp", "pm"),
            )
            preparation(seed, a, r, model)
            arms[a] = r
            writes += len(r.loads)
            if seed in HELD:
                held[a].append(held_reading(r, axis, p))
        comparisons = {}
        for a, b in combinations(ARMS[:4], 2):
            row, err, diff = matched(arms[a], arms[b], pairs)
            if seed in HELD and any(row.values()):
                raise ValueError("held mismatch")
            checks.append([err, diff])
            comparisons[a + "-" + b] = row
        if seed in FREE:
            out[str(seed)] = comparisons
        if seed == 1581103:
            phase = {a: backward(arms[a]) for a in ("pp", "pm")}
        loops.append(loop_score(arms))
    means = {a: np.mean(rows, axis=(0, 2)) for a, rows in held.items()}
    se = float(np.sqrt(3 / 160))
    return dict(
        manifest=prepare.digest(manifest),
        writes=writes,
        pure_pairs=len(checks),
        max_closing_error=float(np.max(checks, axis=0)[0]),
        max_loop_error=float(np.max(checks, axis=0)[1]),
        held_mean={a: x.tolist() for a, x in means.items()},
        se=se,
        held_dipole_z={a: (x[:, 0] / se).tolist() for a, x in means.items()},
        held_loop=summary(loops[: len(HELD)]),
        all_loop=summary(loops),
        original_1581103_home11=phase,
        free=out,
    )


if __name__ == "__main__":
    print(
        json.dumps(
            report(Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT),
            indent=1,
            allow_nan=False,
        )
    )
