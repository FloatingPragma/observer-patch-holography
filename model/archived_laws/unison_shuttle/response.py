"""Conditional predictions of current, held-out work and a signed pulse test."""

from collections import defaultdict
import json

import numpy as np
from scipy.special import logsumexp

from ..chime import sphere
from ..unison_loom import connection, reader
from . import law, records

LAM = np.array([0.001, 0.003, 0.01, 0.03, 0.1, 0.3, 1.0])


def observed(info, tape):
    layout = reader.layout(info)
    a, b = layout.pair.T
    code = sphere._codes(info).reshape(layout.n, -1, 3).transpose(1, 0, 2).astype(int)
    end = code[:, :, -1] // 3 % 3
    start = np.vstack([info["initial_loads"], end[:-1]])
    label = np.arange(len(code))[:, None]
    i = (tape["lab"][:, a] == b[:, None]).argmax(2)
    j = (tape["lab"][:, b] == a[:, None]).argmax(2)
    lower = code[label, a, i]
    upper = code[label, b, j]
    gain = lower // 3 % 3 - lower // 27
    np.testing.assert_array_equal(gain, upper // 27 - upper // 3 % 3)
    return start, end, gain, layout


def schedules(info, tape, layout, start):
    a, b = layout.pair.T
    # Calculate both lists from only the prior record. Check which was used later.
    ids = np.argsort(law.appointments(info)[2])
    fixed = np.broadcast_to(ids, start.shape[:1] + ids.shape)
    delta = start[:, a] - start[:, b]
    scores = np.zeros_like(delta, float)
    scores[1:] = delta[1:] * tape["close"][:-1] - abs(delta[1:]) / 2
    ordered = np.argsort(-scores[:, np.argsort(ids)], axis=1, kind="stable")
    active = np.argsort(ordered, axis=1)
    return fixed, active[:, ids]


def layers(pair, priorities, n):
    """Orders are independent across labels. Peel disjoint ready pairs in parallel."""
    a, b = pair.T
    shape = priorities.shape
    if not np.all(np.bincount(pair.ravel(), minlength=n) == 3):
        raise ValueError("degree")
    depth = np.empty_like(priorities)
    taken = np.zeros((len(priorities), n), int)
    tick = np.arange(len(priorities))
    # This order is used only to form legal disjoint batches, never as elapsed time.
    ordered = np.argsort(priorities, axis=1)
    for p in range(shape[1]):
        edge = ordered[:, p]
        i, j = a[edge], b[edge]
        d = np.maximum(taken[tick, i], taken[tick, j])
        depth[tick, edge] = d
        taken[tick, i] = taken[tick, j] = d + 1
    return [np.nonzero(depth == k) for k in range(depth.max() + 1)]


def forecast(pair, levels, start):
    x = start.astype(float)
    gains = np.empty((len(start), len(pair)))
    for t, e in levels:
        a, b = pair[e].T
        i, j = x[t, a], x[t, b]
        gains[t, e] = (j - i) / 2
        x[t, a] = x[t, b] = (i + j) / 2
    return gains


def price(pair, levels, start, actual, means, weights):
    """Adjoint sweep gives the exact coefficient on each centred spare choice."""
    values = np.zeros_like(start, dtype=float)
    residual = np.empty_like(weights)
    for t, e in reversed(levels):
        a, b = pair[e].T
        r = weights[t, e] + values[t, a] - values[t, b]
        residual[t, e] = r
        values[t, a] -= r / 2
        values[t, b] += r / 2
    expected = float((means * weights).sum())
    np.testing.assert_allclose((values * start).sum(), expected, atol=1e-9)
    result = float((actual * weights).sum())
    raw = residual.ravel() / 2
    # Bound by charging for every edge. Under an alternative ordering the
    # observed path need not even have the same odd totals.
    payment = np.array([np.log(np.cosh(c * raw)).sum() for c in LAM])
    return dict(
        actual=result,
        expected=expected,
        capitals=(np.outer([1.0, -1.0], LAM) * (result - expected) - payment).tolist(),
    )


def summarize(rows):
    gross = np.sum([r["capitals"] for r in rows], axis=0)
    return dict(
        actual=sum(r["actual"] for r in rows),
        expected=sum(r["expected"] for r in rows),
        log_positive=float(logsumexp(gross[0]) - np.log(len(LAM))),
        log_negative=float(logsumexp(gross[1]) - np.log(len(LAM))),
    )


def read(name, info, tape):
    policy, seed, setting = name.split("/")
    start, end, currents, layout = observed(info, tape)
    if len(start) < 2:
        raise ValueError("missing control label")
    p = layout.pair
    i, j = p.T
    schedules_both = schedules(info, tape, layout, start)
    batches = [layers(p, order, layout.n) for order in schedules_both]
    means = [forecast(p, g, start) for g in batches]
    chosen = int(policy == "shuttle")
    # Verify entire local order, even appointments with identical outcomes.
    order = schedules_both[chosen]
    if np.any(i >= j):
        raise ValueError("unordered seam")
    incident = np.empty((len(start), layout.n, 3), int)
    for h in range(layout.n):
        e = np.where((p == h).any(1))[0]
        incident[:, h] = e[np.argsort(order[:, e], axis=1)]
    peers = (i + j)[incident] - np.arange(layout.n)[None, :, None]
    np.testing.assert_array_equal(peers, tape["lab"])
    delta = means[1] - means[0]
    split = [price(p, g, start, currents, m, delta) for g, m in zip(batches, means)]
    avg = (tape["lo"] + tape["hi"]) / 2
    reduction = -float((delta * avg).sum()) / 6
    norm2 = float((delta**2).sum())
    np.testing.assert_allclose(split[1]["expected"] - split[0]["expected"], norm2)
    # The external drive is known to the experimenter; read its actual
    # orientation from mesh rings independently of the transaction record.
    pulse = connection.central(law.Experiment(False, 1).pulse(connection.Mesh(info)))
    return dict(
        writes=len(start), separation=norm2, reduction=reduction, split=split
    ), dict(
        start=start[:2],
        end=end[:2],
        received=avg[1],
        gains=currents[:2],
        pulse=pulse,
        contrasts=tape["lo"][:2] - tape["hi"][:2],
        predictions=means[chosen][1],
    )


def compare(plus, minus):
    np.testing.assert_array_equal(plus["start"], minus["start"])
    np.testing.assert_array_equal(plus["gains"][0], minus["gains"][0])
    np.testing.assert_allclose(plus["contrasts"], minus["contrasts"], atol=1e-13)
    d = plus["pulse"]
    np.testing.assert_array_equal(d, minus["pulse"])

    def project(k):
        return -float(d @ (plus[k] - minus[k]))

    np.testing.assert_allclose(
        plus["received"] - minus["received"], 2 * d, atol=1.0e-12
    )

    def calibration(z):
        return float(d @ z["received"] / (d @ d))

    moved = plus["end"][1] - minus["end"][1]
    assert moved.sum() == 0
    return dict(
        read_plus=calibration(plus),
        read_minus=calibration(minus),
        gain=float(-d @ (plus["gains"][1] - minus["gains"][1])),
        predicted=project("predictions"),
        changed_homes=int(np.count_nonzero(moved)),
        changed_edges=int(np.count_nonzero(plus["gains"][1] != minus["gains"][1])),
    )


def total(rows):
    length = sum(x["separation"] for x in rows)
    return dict(
        writes=sum(x["writes"] for x in rows),
        separation=length,
        reduction=sum(x["reduction"] for x in rows),
        se=float(np.sqrt(length / 12)),
        ballot=summarize([x["split"][0] for x in rows]),
        work=summarize([x["split"][1] for x in rows]),
    )


def run():
    raw, initial = {}, {}
    panels = defaultdict(list)
    for name, info, tape in records.cases():
        row, init = read(name, info, tape)
        raw[name], initial[name] = row, init
        policy, _, setting = name.split("/")
        panels[policy + "/" + setting].append(row)
    pulse = {}
    for k in initial:
        if k.endswith("/plus"):
            tag = k.rsplit("/", 1)[0]
            pulse[tag] = compare(initial[k], initial[tag + "/minus"])
    return dict(
        manifest=records.booking.digest(records.ROOT / "manifest.json"),
        pulse=pulse,
        groups={k: total(v) for k, v in panels.items()},
        individual={k: total([v]) for k, v in raw.items()},
    )


if __name__ == "__main__":
    result = run()
    (records.HERE / "response.json").write_text(
        json.dumps(result, indent=1, allow_nan=False) + "\n"
    )
    print(json.dumps(result["groups"], indent=1))
    print(json.dumps(result["pulse"], indent=1))
