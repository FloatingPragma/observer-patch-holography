"""Retrospective scalar-phase controls on the actual 60 Thread cap deliveries."""

import json
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from scipy.sparse.csgraph import shortest_path

from ...chime import ports, sphere
from ...unison_loom import connection, reader
from ...unison_weave.law import setup
from ..caps import prepare
from ..caps import read as caps

HERE = Path(__file__).parent
FLOOR = 1e-6
TOL = 1e-7
MANIFEST = "66e03222d50e4cba3181985df6b3869b43b3ab859dd727dc28b8980e294f4a42"


def traces(x):
    return x[..., ::2] + 1j * x[..., 1::2]


def peak(x):
    return float(np.max(np.abs(x), initial=0.0))


@dataclass
class Prediction:
    gain: np.ndarray
    values: np.ndarray
    difference: float


def predict(info, peers, opening):
    """Only the contact records, appointments and first opening contrasts enter."""
    n = info["passes"]
    if (
        "seed" in info
        or "prepared" in info
        or peers.shape != (n, 80, 3)
        or opening.shape != (120,)
    ):
        raise ValueError("wrong input")
    codes = sphere._codes(info).reshape(80, n, 3).transpose(1, 0, 2).astype(int)
    mesh = connection.Mesh(info)
    other = reader.layout(info)
    np.testing.assert_array_equal(mesh.ends, other.pair)
    axes = setup(info)[-1]
    z = np.expm1(1j * (np.sqrt(connection.S) * opening[:, None, None] / 2))
    u = np.eye(5) + z * ports.P[axes] + z.conj() * ports.Q[axes]
    v = reader.pulses(ports.H[other.port], opening / np.sqrt(12))
    e, f = np.zeros_like(u), np.zeros_like(v)
    a, b = mesh.ends.T
    gains, values = [], []
    error = 0.0
    for lab, words in zip(peers[:20], codes[:20], strict=True):
        low = words[a, (lab[a] == b[:, None]).argmax(1)]
        high = words[b, (lab[b] == a[:, None]).argmax(1)]
        gain = low // 3 % 3 - low // 27
        current = high // 27 - high // 3 % 3
        np.testing.assert_array_equal(gain, current)
        loops, gradient = mesh.evaluate(u)
        pred = traces(connection.channels(loops))
        alt, force = reader.loops_and_gradient(other, v)
        error = max(error, peak(pred - traces(alt)))
        gains.append(gain)
        values.append(pred)
        u, e = mesh.step(u, e, gain, gradient)
        f += current[:, None, None] * reader.Y - reader.H * force
        v = v @ reader.drift(f)
    if error > TOL:
        raise ArithmeticError("loop prediction differs", error)
    return Prediction(np.stack(gains), np.stack(values), error)


def observe(case, meta):
    """Verify both complete seals and every column before extracting a forecast."""
    info, tape, _ = caps.verify(caps.ROOT / case, meta)
    opening = tape["lo"][0] - tape["hi"][0]
    pred = predict(info, tape["lab"], opening)
    return info, opening, pred, traces(tape["rate"][:20])


def support(info, change):
    mesh = connection.Mesh(info)
    curl = np.zeros(mesh.size)
    for corners, edges, reverse in mesh.rings:
        curl[corners] = (change[edges] * np.where(reverse, -1, 1)).sum(1)
    source = np.flatnonzero(curl)
    if len(source) != 2 or not np.all(abs(curl[source]) == 2):
        raise ValueError("unexpected cut")
    graph = np.zeros((mesh.size, mesh.size))
    for a, b, c in info["faces"]:
        graph[a, b] = graph[b, c] = graph[c, a] = 1
    hops = shortest_path(graph, directed=False, indices=source).min(0)
    rotate = np.exp(1j * curl[:, None] * np.array([1 / 9, -1 / 6]))
    return hops, rotate


def pair_limit(a, b):
    n = min(len(a), len(b))
    mismatch = np.flatnonzero((a[1:n] != b[1:n]).any(1))
    return int(mismatch[0] + 2) if len(mismatch) else n


def compare(rows, held):
    """One pp contrast per arm, ending before any changed later kick is read."""
    info, first, baseline, U = rows["pp"]
    control = {}
    pattern = prepare.design()[1]
    cut = pattern.any(0)
    np.testing.assert_array_equal(baseline.gain[0, cut], pattern.sum(0)[cut])
    for name, (head, opening, p, V) in rows.items():
        if any(info[k] != head[k] for k in ("faces", "ballots", "neighbors")):
            raise ValueError("different chart")
        np.testing.assert_array_equal(first, opening)
        change = p.gain[0] - baseline.gain[0]
        np.testing.assert_array_equal(
            change, prepare.source(pattern, name) - pattern.sum(0)
        )
        if held and (len(V) != 20 or p.gain[1:].any() or p.gain[0, ~cut].any()):
            raise ValueError("missing stationary interval")
        stop = pair_limit(baseline.gain, p.gain)
        if stop < 2:
            raise ValueError("missing second write")
        a, b, u, v = baseline.values[:stop], p.values[:stop], U[:stop], V[:stop]
        residual = peak((v - u) - (b - a))
        if residual > TOL:
            raise ArithmeticError("inconsistent common noise")
        stats = dict(through=stop, calculation=p.difference, paired_error=residual)
        control[name] = stats
        if name != "flip":
            stats["blank"] = max(peak(u - v), peak(a - b))
            if stats["blank"] > TOL:
                raise ArithmeticError("gradient changed loop")
            continue
        hops, rotate = support(info, change)
        early = np.arange(1, stop + 1)[:, None] < 2 + hops
        stats.update(
            before_support=max(peak((a - b)[early]), peak((v - u)[early])),
            rotation_error=peak(b[1] - rotate * a[1]),
            second_magnitude_change=peak(abs(b[1]) - abs(a[1])),
            second_complex_change=peak(b[1] - a[1]),
        )
        if (
            max(
                stats[k]
                for k in ("before_support", "rotation_error", "second_magnitude_change")
            )
            > TOL
        ):
            raise ArithmeticError("bad support or scalar blank")
        bundle = np.stack((a, u, b, v))[:, 2:, hops > 0]
    return control, bundle, hops


def clean_terms(a, u, b, v, remove):
    """Paired test. Real rows grouped by (corner,block) within one start."""
    diff = v - u
    expected = b - a
    keep = (abs(diff) >= FLOOR) & (abs(expected) >= FLOOR)
    direction = np.divide(diff, abs(diff), out=np.zeros_like(diff), where=keep)
    weight = np.divide(
        abs(b) ** 2 - abs(a) ** 2, abs(expected), out=np.zeros(a.shape), where=keep
    )
    if remove:
        for index in np.ndindex(a.shape[1:]):
            m = (slice(None), *index)
            z = direction[m]
            design = np.stack((z.real, z.imag), axis=1)
            w = weight[m]
            w -= design @ np.linalg.lstsq(design, w, rcond=None)[0]
            if peak(design.T @ w) > 1e-8:
                raise ArithmeticError("offset drift")
    signal = np.real((v + u) * direction.conj())
    forecast = np.real((b + a) * direction.conj())
    return np.array(
        [
            keep.sum(),
            np.sum(weight * signal),
            np.sum(weight * forecast),
            np.sum(weight**2),
        ]
    )


def paired(bundles, remove):
    n, obs, pred, sq = sum(clean_terms(*z, remove) for z in bundles)
    if sq < 1e-14:
        return dict(kept=int(n), score=None, expected=None)
    return dict(
        kept=int(n),
        score=float(obs / np.sqrt(12 * sq)),
        expected=float(pred / np.sqrt(12 * sq)),
    )


def score(bundles):
    a, u, b, v = np.concatenate(bundles, axis=1)
    result = dict(
        points=a.size, paired=paired(bundles, False), static_free=paired(bundles, True)
    )
    if not a.size:
        return result
    gap = np.maximum(abs(b) - abs(a), 0.0)
    w = np.divide(b * gap, abs(b), out=np.zeros_like(b), where=abs(b) > 0)
    norm = np.linalg.norm(w)
    if norm < 1e-12:
        return result
    ceiling = (abs(a) * gap).sum()

    def against(z):
        return float((np.vdot(w, z).real - ceiling) / (np.sqrt(3) * norm))

    q = abs(b) ** 2 - abs(a) ** 2
    scale = np.sqrt(np.sum(q**2 * (36 + 12 * abs(a) ** 2)))

    def squared(z):
        return float(np.sum(q * (abs(z) ** 2 - 6 - abs(a) ** 2)) / scale)

    result.update(
        grows=int((gap > FLOOR).sum()),
        disk=dict(
            score=against(v),
            reference=against(u),
            expected=against(b),
            residual=against(v) - against(b),
        ),
        square=dict(
            score=squared(v), reference=squared(u), expected=float(np.sum(q**2) / scale)
        ),
    )
    return result


def channels(bundles):
    return dict(
        both=score(bundles),
        triplet=score([z[..., 0:1] for z in bundles]),
        doublet=score([z[..., 1:] for z in bundles]),
    )


def report():
    path = caps.ROOT / "manifest.json"
    manifest = json.loads(path.read_bytes())
    cases = manifest.pop("cases")
    if (
        prepare.digest(path) != MANIFEST
        or manifest != prepare.pin()
        or list(cases) != list(prepare.BOOK)
    ):
        raise ValueError("changed run")
    checks = {}
    groups = {"held": [], "free": []}
    for seed in prepare.HELD + prepare.FREE:
        sample = {
            arm: observe(key, cases[key])
            for key, (j, arm) in prepare.BOOK.items()
            if j == seed
        }
        held = seed in prepare.HELD
        checks[seed], bundle, hops = compare(sample, held)
        groups["held" if held else "free"].append(bundle)
        checks[seed]["outside"] = score([bundle])
    return dict(
        plan=prepare.digest(HERE / "PLAN.md"),
        manifest=MANIFEST,
        receivers=[0, 79],
        source=np.flatnonzero(hops == 0).tolist(),
        shells=np.bincount(hops.astype(int)).tolist(),
        checks=checks,
        **{k: channels(v) for k, v in groups.items()},
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
