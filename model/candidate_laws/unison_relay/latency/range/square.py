"""Read controlled electric lags and paired contact replies at the same four edges."""

from collections import Counter
from itertools import combinations
import json

import numpy as np
from scipy.sparse.csgraph import shortest_path

from ....unison_reply import front, packet
from ...exchange import bearing, depth
from ...radar import read as radar, support
from ...local_reply import read as local, journal

# Rows are sources. The first square uses the actual request and answer
# edges of fixed 38. Also retain two square checks with common angles.
SQUARES = ((1, 9, 11, 5), (1, 9, 16, 2), (5, 9, 12, 6))


def square(lags, angles, half, pattern):
    a, b, x, y = pattern
    ids = [support.EDGES.index(edge) for edge in (a, b)]
    idx = np.ix_(ids, [x, y])
    bins = lags[idx]
    np.testing.assert_array_equal(bins, [[3, 1], [1, 3]])
    return dict(
        sources=[a, b],
        receivers=[x, y],
        sweeps=[[2 * k, 2 * k + 1] for k in ids],
        degrees=angles[idx].tolist(),
        lags=bins.tolist(),
        half_differences=half[ids, :4][:, :, [x, y]].transpose(0, 2, 1).tolist(),
    )


def forecast(c, sources, steps, adjacent_distances=None):
    """Timing countermodels, not additional simulations. Incidence and gains only.

    With all adjacent packets delivered by the next local update, each
    row reconstructs its two signed ring sums from only those packets.
    Distances do not appear in any other operation.
    """
    adjacent = abs(c) @ abs(c).T > 0
    if adjacent_distances is not None:
        d = adjacent_distances[adjacent]
        if not (np.all(d >= 0) and np.all(d < 1)):
            raise ValueError("a packet could miss its next update")
    field = np.eye(len(c))[sources]
    angle = field / 3
    samples = [field.copy()]
    for k in range(1, steps):
        field -= depth.force(angle @ c) @ c.T
        angle += field / 3
        samples.append(field.copy())
    return np.array(samples).transpose(1, 0, 2)


def control(half, c, mid, lag):
    adjacent = abs(c) @ abs(c).T > 0
    np.fill_diagonal(adjacent, False)
    hops = shortest_path(adjacent, unweighted=True)[support.EDGES].astype(int)
    np.testing.assert_array_equal(hops[lag >= 0], lag[lag >= 0])
    silence = lag == -1
    if not np.all(hops[silence] == 2):
        raise ValueError("unexpected silent class")
    # The supplied single-pulse response has an exact invariant
    # three-column sector. Check cancellation with integer operations.
    integer = c.astype(int)
    np.testing.assert_array_equal(integer, c)
    weights = np.stack([integer @ bearing.pattern(integer, e) for e in support.EDGES])
    np.testing.assert_array_equal((weights == 0).all(axis=-1), silence)
    models = []
    for radius in (0.05, 0.08, 1e-5, 5e-6):
        # Different flat optical balls. A word on each of the traced
        # five-contact routes can also arrive by its respective close.
        dist = mid * radius
        predicted = forecast(c, support.EDGES, half.shape[1], dist)
        error = float(np.max(abs(predicted - half)))
        if error > 1e-10:
            raise ValueError("waveforms")
        models.append(
            dict(
                radius=radius,
                longest_neighbor=float(dist[adjacent].max()),
                remote_times=[float(dist[1, 11]), float(dist[9, 5])],
                longest_five_contact_bound=10 * radius,
                max_error=error,
            )
        )
    return dict(
        self=int((lag == 0).sum()),
        visible=int((lag > 0).sum()),
        silent=int(silence.sum()),
        silent_max=float(abs(half.transpose(0, 2, 1)[silence]).max()),
        samples=half.size,
        optical_balls=models,
    )


def electric():
    provenance, faces, delta, half, _ = support.histories()
    v, g, _, error = support.recover(delta)
    mid = support.distances(faces, v, g)["midpoint"]
    labels = np.array([0, 36, 60, 72, 90, 108, 120, 144, 180])
    residual = abs((1 - mid**2 / 2)[:, :, None] - np.cos(np.deg2rad(labels)))
    if residual.min(axis=2).max() >= 1e-9:
        raise ValueError("angular labels")
    angles = labels[residual.argmin(axis=2)][support.EDGES]
    lag = support.first(half, 1e-8) - 1
    for tol in (1e-10, 1e-6):
        np.testing.assert_array_equal(lag, support.first(half, tol) - 1)
    frames = [square(lag, angles, half, p) for p in SQUARES]
    count = 0
    for u, w in combinations(range(len(lag)), 2):
        right = np.sum((lag[u] == 3) & (lag[w] == 1))
        left = np.sum((lag[u] == 1) & (lag[w] == 3))
        count += int(right * left)
    sweep = support.runs
    with np.load(sweep.DATA, allow_pickle=False) as archive:
        i, t, _ = packet.unpack(archive, "sweep-0")
        np.testing.assert_array_equal(front.field.layout(i).pair, sweep.PAIRS)
        d, c = radar.calibration()
        np.testing.assert_array_equal(
            c.T @ c, depth.contact_operator(t["lab"][0], i["faces"])
        )
        np.testing.assert_array_equal(d @ c, 0)
        # Full turns put the single-pulse responses in the calibrated
        # scalar sector. Check each sign, not just the first launch.
        for j in range(provenance["sweep"]):
            _, t, _ = packet.unpack(archive, f"sweep-{j}")
            np.testing.assert_allclose(
                abs(t["lo"][0] - t["hi"][0]),
                2 * np.pi * np.sqrt(12),
                rtol=0,
                atol=1e-12,
            )
    return dict(
        archive=provenance,
        gram_error=error,
        rectangles=count,
        squares=frames,
        compatibility=control(half, c, mid, lag),
    )


def changed(off, on, k):
    """Use delivered contact words to predict all closing differences at the switch."""

    def gain(arm):
        i, t, _ = arm
        mesh = front.field.layout(i)
        np.testing.assert_array_equal(mesh.pair, support.runs.PAIRS)
        return front._gains(mesh, front._words(i)[:k], t["lab"][:k])[-1]

    np.testing.assert_array_equal(off[1]["rate"][k - 1], on[1]["rate"][k - 1])
    predicted = gain(on) - gain(off)
    measured = on[1]["close"][k - 1] - off[1]["close"][k - 1]
    np.testing.assert_allclose(measured, predicted, rtol=0, atol=1e-10)
    return measured


def routes():
    panel = local.runs
    rows = json.loads(panel.BOOK.read_bytes())["cases"]
    initial = {}
    for key, arm in panel.load():
        if key.startswith("fixed-38-"):
            initial[key[9:]] = arm, journal.observe(arm, rows[key], key.endswith("-1"))
    off, on = initial["0-0"], initial["1-0"]
    journal.pair(off, on, (0, 1), True)
    change = changed(off[0], on[0], 2)
    np.testing.assert_allclose(change[[1, 11]], -1, atol=1e-10, rtol=0)
    if off[1]["request"] or not on[1]["request"]:
        raise ValueError("request")
    request = local.trace_vacancy(on[0][0], on[0][1], 2)
    if request != [1, 0, 4, 7, 17, 12]:
        raise ValueError("request contacts")

    counts = Counter()
    samples = []
    provenance = []
    for panel in (local.fresh, local.repeat):
        rows = json.loads(panel.BOOK.read_bytes())["cases"]
        provenance.append(
            dict(
                receipt=packet.digest(panel.BOOK),
                archive=packet.digest(panel.DATA),
                runs=len(rows),
            )
        )
        for (name, p, n, r, b), (key, arm) in zip(
            panel.cases(), panel.load(), strict=True
        ):
            if name != key:
                raise ValueError("suffix key")
            audit = journal.observe(arm, rows[key], b)
            if not audit["request"] or audit["fire"] != bool(b):
                raise ValueError("feedback input")
            if not b:
                if audit["answer"]:
                    raise ValueError("false positive")
                prior = arm, audit
                continue
            journal.pair(prior, (arm, audit), (11, 12), True)
            reply = changed(prior[0], arm, 3)
            i, t, _ = arm
            w = front._words(i)
            intermediate = journal.vacant(w[2, 1, 1])
            final = int(audit["answer"])
            other = (p, n) != ("fixed", 38)
            if other and intermediate:
                raise ValueError("unexpected path")
            counts["other" if other else "fixed"] += 1
            if not other:
                local.match(arm, initial["1-1"][0])
                local.match(prior[0], initial["1-0"][0])
            departed = journal.departure(arm)
            counts["no_departure"] += int(not departed)
            if not departed and (p, n) != ("fixed", 11):
                raise ValueError("departure control")
            np.testing.assert_allclose(
                reply[[9, 5]], [-int(departed), -intermediate], rtol=0, atol=1e-10
            )
            if not intermediate:
                if final:
                    raise ValueError("late arrival")
                continue
            np.testing.assert_array_equal(t["lab"][1, 12], [17, 11, 13])
            np.testing.assert_array_equal(t["lab"][2, 1], [0, 5, 2])
            if not departed or w[2, 1, 1] != 28:
                raise ValueError("missing return")
            if final and local.trace_vacancy(i, t, 3) != [12, 11, 10, 15, 5, 1]:
                raise ValueError("answer contacts")
            counts["intermediate"] += 1
            counts["final"] += final
            samples.append(
                dict(
                    name=key,
                    reply_shift=float(reply[5]),
                    words_1=w[2, 1].tolist(),
                    seal=audit["stamp"],
                )
            )
    return dict(
        opening_receipt=packet.digest(local.runs.BOOK),
        opening_archive=packet.digest(local.runs.DATA),
        suffixes=provenance,
        edges={
            str(j): list(support.runs.PAIRS[j]) for j in (1, 11, 9, 5, 0, 16, 2, 12, 6)
        },
        request=request,
        request_shift=float(change[11]),
        counts=dict(counts),
        arrivals=samples,
    )


def report():
    return dict(electric=electric(), contact=routes())


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
