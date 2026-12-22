"""A remote scale using two recipients' impulses and work on one certified route."""

from collections import Counter
from itertools import combinations
import numpy as np
from ...unison_counterflow.node import Band, obs
from ...unison_tally.meters import require
from ..weigh import agree, paired
from .read import U


def order(visits):
    """Any legal order from the received local precedence lists."""
    done = [0] * len(visits)
    edges = []
    while min(done) < 3:
        size = len(edges)
        for i, row in enumerate(visits):
            if done[i] == 3:
                continue
            j = row[done[i]]
            if done[j] < 3 and visits[j][done[j]] == i:
                edges.append((i, j))
                done[i] += 1
                done[j] += 1
        require(len(edges) > size, "local appointments cycle")
    return edges


def trace(near, visits, marks, exits, captures, emissions):
    """Use only the occurrence of collisions and local order. No meter magnitudes."""
    schedule = [(i, j, near[i].index(j), near[j].index(i)) for i, j in order(visits)]
    # Before any capture the reserve is shared. In that case the
    # exchange hypothesis passes a preparation to the other home.
    fresh = [True] * len(near)
    quiet, unknown = None, False
    content = [quiet] * len(near)
    tracks = {}
    for t in range(1, len(marks)):
        for i, j, k, l in schedule:
            if not (fresh[i] and fresh[j]):
                content[i] = content[j] = unknown
                continue
            for b, c, x, y in ((i, j, k, l), (j, i, l, k)):
                key = content[b]
                if key:
                    tracks[key].append((t, b, c, x, y, content[c] is quiet))
            content[i], content[j] = content[j], content[i]
        for i in np.flatnonzero(marks[t].sum(axis=1) | emissions[t].any(axis=1)):
            i = int(i)
            if np.any(captures[t, i]):
                fresh[i] = False
            if (
                content[i] is quiet
                and fresh[i]
                and marks[t, i].sum() == U
                and exits[t, i].sum() == U
                and not emissions[t, i].any()
            ):
                x, y = int(marks[t, i].argmax()), int(exits[t, i].argmax())
                require(x != y, "recoil axes")
                key = (t, i, x, y)
                content[i] = key
                tracks[key] = []
            else:
                content[i] = unknown
    return tracks


def invert(a, b):
    """Both pairs are read locally by the receiving ends. All inputs are in meter units."""
    h, w = a
    k, v = b
    if not agree(w, v):
        return "work_conflict"
    W = w.common(v)
    if W.h <= 0:
        return "work_sign"
    if W.l <= 0:
        return "small_work"
    y, p = sorted((h, k), key=lambda x: x.l)
    if y.h >= p.l:
        return "ambiguous"
    R = (p * p + y * y - W * W) / (2 * W)
    V = (p * p - y * y - W * W) / (2 * W)
    if R.h <= 0 or V.h <= y.l:
        return "inconsistent"
    if R.l <= 0 or V.l <= y.h:
        return "weak"
    m = ((V - y) * (V + y)).root()
    # Alternative using the larger pressure only and inferred reserve.
    u = p * p / W - R
    require(agree(u, V + W), "two energy identities")
    if max(m.width(), R.width()) > 0.02:
        return "wide"
    return dict(p=p, y=y, W=W, R=R, m=m)


def address(rows, t, i):
    return [int(i), int(rows[t, i, 0])]


def select(path, i, readouts, counts, outcomes):
    """Choose chronologically, counting all candidate pairs even after the first."""
    remote = []
    for n, (s, b, c, k, l, empty) in enumerate(path):
        if n == 0 or not empty or c == i:
            continue
        h, w = readouts[s, c, l]
        counts["recipients"] += 1
        if not h:
            counts["silent"] += 1
            continue
        remote.append((n, c, obs(abs(h) / U), obs(w / U)))
    first = None
    for a, b in combinations(remote, 2):
        if a[1] == b[1] or agree(a[2], b[2]):
            continue
        r = invert(a[2:], b[2:])
        status = r if isinstance(r, str) else "resolved"
        outcomes[status] += 1
        if first is None or (b[0], a[0]) < first[:2]:
            first = b[0], a[0], r
    return first


def weigh(rows, meter, near, visits):
    tracks = trace(
        near,
        visits,
        rows[:, :, 3:6],
        meter[:, :, :, 4],
        meter[:, :, :, 5],
        meter[:, :, :, 9],
    )
    counts = Counter(sources=len(tracks))
    outcomes = Counter()
    examples = []
    for (t, i, x, y), path in tracks.items():
        first = select(path, i, meter[:, :, :, 7:9], counts, outcomes)
        if first is None:
            counts["no_pair"] += 1
            continue
        last, early, r = first
        if isinstance(r, str):
            counts[r] += 1
            continue
        counts["resolved"] += 1
        # The source clocks, actual impact pressures, and subsequent
        # recipients play no role in the scale reading above.
        p, y0, m, R = r["p"], r["y"], r["m"], r["R"]
        measured = [obs(q / U) for q in (meter[t, i, x, 0], meter[t, i, y, 2])]
        valid = agree(p, measured[0]) and agree(y0, measured[1])
        counts["pressure" if valid else "pressure_miss"] += 1
        counts["reserve" if R.admits(1) else "reserve_miss"] += 1
        timing = paired(rows[t - 1 : t + 1, i], 1, x, y)
        clock = None
        if timing is None or timing[-1] is None:
            counts["no_clock"] += 1
        else:
            q, phi, theta, local, m0 = timing
            clock = m0.values()
            counts["clock" if agree(m, m0) else "clock_miss"] += 1
            inferred = 2 * phi / m
            counts[
                (
                    "time"
                    if agree(inferred, local) and agree(inferred, theta)
                    else "time_miss"
                )
            ] += 1
        # Follow the signed cyclic comparison, without consulting the
        # intermediate impulses. Score every later quiet recipient.
        token = [Band(0) for _ in range(3)]
        token[x], token[y] = -p, -y0
        reads = []
        for n, (s, b, c, k, l, empty) in enumerate(path):
            token = [(-1 if j == l else 1) * token[(k - (j - l)) % 3] for j in range(3)]
            if not empty or c == i:
                continue
            h, w = meter[s, c, l, 7:9]
            if n in (early, last):
                reads.append([address(rows, s, c), int(h), int(w)])
            elif n > last:
                ok = agree(obs(h / U), token[l]) and agree(obs(w / U), r["W"])
                counts["later" if ok else "later_miss"] += 1
                counts["later_nonzero"] += int(bool(h))
        examples.append(
            dict(
                source=address(rows, t, i),
                readings=reads,
                steps=[early + 1, last + 1],
                scale={k: v.values() for k, v in r.items()},
                clock=clock,
                impacts=[z.values() for z in measured],
            )
        )
    return dict(counts=dict(counts), every_pair=dict(outcomes), events=examples)
