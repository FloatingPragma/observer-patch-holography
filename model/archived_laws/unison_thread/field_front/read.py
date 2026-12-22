"""Independent loop alignment and matched closing on the actual 117093 records."""

import json
from pathlib import Path

import numpy as np
from scipy.sparse.csgraph import shortest_path
from scipy.stats import chi2

from ...unison_shuttle import response
from ..field_return import audit, packet, read, run

HERE = Path(__file__).parent
SD = np.sqrt(78 / 25)
T = run.LAST


def peak(z):
    return float(np.max(abs(z), initial=0.0))


def measured_i(y):
    return (2 * y[..., 1] - 3 * y[..., 3]) / 5


def geometry(info, mesh):
    op = np.zeros((480, 162))
    for vs, ids, rev in mesh.rings:
        op[ids, vs[:, None]] = -(1 - 2 * rev) * 2 / ids.shape[1]
    # A second adjacency calculation uses only the shared chart and home pairs.
    ab = np.array(
        [sorted(set(info["faces"][i]) & set(info["faces"][j])) for i, j in mesh.pair]
    )
    graph = (ab[:, None, :, None] == ab[None, :, None, :]).any((2, 3))
    np.testing.assert_array_equal(graph, abs(op) @ abs(op).T > 0)
    return op, shortest_path(graph, directed=False).astype(int)


def onset_mask(gain, op, dist):
    sources = np.argwhere(gain != 0)
    onset = np.min(sources[:, 0, None] + 1 + dist[sources[:, 1]], axis=0)
    reached = np.zeros(len(op), bool)
    for i, x in enumerate(gain, 1):
        corners = (op[reached] != 0).any(0)
        reached |= (op[:, corners] != 0).any(1) | (x != 0)
        np.testing.assert_array_equal(reached, onset <= i)
    return onset


def first(x, eps=0.0):
    hit = np.flatnonzero((abs(x) > eps).reshape(len(x), -1).any(1))
    return int(hit[0] + 1) if len(hit) else None


def front(gain, delta, op, dist):
    onset = onset_mask(gain, op, dist)
    idx = np.arange(len(op))
    labels = np.arange(1, len(gain) + 1)[:, None]
    if np.any(delta[labels < onset]):
        raise ValueError("premature closing difference")
    report = {}
    for eps in (0.0, 1e-12, 1e-9, 1e-7, 1e-5):
        seen = abs(delta) > eps
        actual = np.where(seen.any(0), seen.argmax(0) + 1, len(delta) + 1)
        report[str(eps)] = dict(
            delays=np.bincount((actual - onset)[seen.any(0)]).tolist(),
            missing=int((~seen.any(0)).sum()),
        )
    return dict(
        first_by_write=np.bincount(onset)[1:].tolist(),
        smallest=float(np.min(abs(delta[onset - 1, idx]))),
        thresholds=report,
    )


def align(i, mean, low, high, blank):
    t = np.arange(low - 1, high)
    y = i[t]
    centre = mean[t]
    error = float(np.linalg.norm((y - centre) / SD) ** 2)
    result = dict(
        labels=[low, high], n=y.size, square=error, tail=float(chi2.sf(error, y.size))
    )
    for tag, index in (("earlier", -1), ("later", 1)):
        other = mean[t + index]
        diff = centre - other
        norm = np.linalg.norm(diff)
        if norm < 1e-12:
            result[tag] = None
            continue
        direction = diff / (norm * SD)
        result[tag] = dict(
            half_separation=float(norm / (2 * SD)),
            score=float(np.sum((y - (centre + other) / 2) * direction)),
            blank=None if blank is None else float(np.sum(blank[t] * direction)),
        )
    return result


def projected(op, z, obs, t0, t1, at, blank=None):
    # A rectangular SVD gives the noise-orthonormal recoverable coordinates.
    u, s, v = np.linalg.svd(op, full_matrices=False)
    keep = s > 1e-10
    pred = z @ u[:, keep] / s[keep]
    miss = peak(z - pred @ (s[keep, None] * u[:, keep].T))
    if miss > 1e-9:
        raise ArithmeticError("incompatible measured force")
    y = obs @ v[keep].T
    check = None if blank is None else blank @ v[keep].T
    return dict(
        rank=int(keep.sum()),
        projection_error=miss,
        window=align(y, pred, t0, t1, check),
        onset=align(y, pred, at, at, check),
    )


def station(data, mesh, delta, gain, home, a, b):
    edges = np.flatnonzero(np.any(mesh.pair == home, axis=1))

    def get(k):
        info, tape, _ = data[k]
        words = response.sphere._codes(info).reshape(320, -1, 3)[home, :T].astype(int)
        return tape["lab"][:T, home], words

    left, right = get(a), get(b)
    d = delta[:, edges]
    at = first(d, 1e-7)
    e = d[at - 1]
    i = np.linalg.norm(e)

    def observation(key):
        meter = data[key][1]
        return ((meter["lo"][at] + meter["hi"][at]) / 2)[edges]

    measured = observation(a) - observation(b)
    return dict(
        home=home,
        edges=edges.tolist(),
        closing=at,
        amplitude=e.tolist(),
        previous=peak(d[: at - 1]),
        appointment=first(left[0] - right[0]),
        word=first(left[1] - right[1]),
        transfer=first(gain[:, edges]),
        independent_pair_sd=float(i / np.sqrt(6)),
        opening_score=float(measured @ e / (np.sqrt(6) * i)),
        one_arm_separation=float(i / np.sqrt(3)),
    )


def report():
    data = {k: packet.receive(k) for k in run.KEYS}
    mesh = response.observed(*data["A"][:2])[-1]
    op, dist = geometry(data["A"][0], mesh)
    gains = {}
    close = {}
    loops = {}
    predicted = {}
    force = {}
    for key, (info, tape, signs) in data.items():
        g = audit.validate(key, info, tape, signs)[0][:T].astype(int)
        gains[key] = g
        close[key] = tape["close"]
        loops[key] = measured_i(tape["rate"])
        root = read.source(info, tape)
        np.testing.assert_array_equal(root[1], read.source(*data["A"][:2])[1])
        outlet = 222 if key == "A" else 224
        recon = read.predict(*root, outlet, direct=True)
        force[key] = measured_i(recon[0])
        predicted[key] = recon[1] + g + force[key] @ op.T
    blank = loops["B"] - loops["BX"]
    if np.any(close["B"] != close["BX"]) or np.any(gains["B"] != gains["BX"]):
        raise ValueError("failed blank")
    np.testing.assert_array_equal(
        close["A"][:13] - close["B"][:13], close["AX"][:13] - close["BX"][:13]
    )
    out = dict(
        plan=run.digest(HERE / "PLAN.md"),
        align_plan=run.digest(HERE / "ALIGN_PLAN.md"),
        packet=run.digest(packet.ROOT / "hashes.json"),
        manifest=run.digest(packet.ROOT / "manifest.json"),
        receivers=list(run.RECEIVERS),
        blank_through=T,
        blank_loop_difference_norm=float(np.linalg.norm(blank[2:])),
    )
    sources = []
    for label, b, stop, lo, hi, at, home in (
        ("out", "B", 13, 4, 13, 4, 53),
        ("back", "AX", 78, 15, 77, 16, 131),
    ):
        delta = close["A"] - close[b]
        gain = gains["A"] - gains[b]
        t = first(gain)
        src = np.flatnonzero(gain[t - 1])
        sources.append(src)
        z = delta - np.vstack([np.zeros(480), delta[:-1]]) - gain
        obs = loops["A"] - loops[b]
        error = peak(predicted["A"] - predicted[b] - delta)
        force_error = peak(z - (force["A"] - force[b]) @ op.T)
        if max(error, force_error) > 1e-6:
            raise ArithmeticError("different surface prediction")
        local = np.any(mesh.pair == home, axis=1)
        control = blank if b == "AX" else None
        out[label] = dict(
            start=t,
            edges=src.tolist(),
            changes=gain[t - 1, src].tolist(),
            through=stop,
            front=front(gain[:stop], delta[:stop], op, dist),
            station=station(data, mesh, delta, gain, home, "A", b),
            surface_error=error,
            force_error=force_error,
            local=projected(op[local], z[:, local], obs, lo, hi, at, control),
            pooled=projected(op, z, obs, lo, hi, at, control),
        )
        if b == "AX":
            out[label]["sender"] = station(data, mesh, delta, gain, 281, "A", b)
    launch, reply = sources
    out["separation"] = dist[launch][:, reply].tolist()
    out["launch_endpoints"] = mesh.pair[launch].tolist()
    out["reply_endpoints"] = mesh.pair[reply].tolist()
    return out


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
