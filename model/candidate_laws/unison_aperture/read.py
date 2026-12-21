"""Follow unlabelled charges in the comparisons delivered to a single receiver."""

from collections import Counter, defaultdict
from hashlib import sha256
import json
import math
from pathlib import Path
import sys
import numpy as np

from ..chime import memory, sphere
from ..unison_return_field.replay import delivered
from ..unison_tally.meters import require, OPEN, OTHER
from ..unison_opposed.wave import align, E
from .law import LAW, N, WIDTH, settings, PANELS
from .inverse import decode, one, honest, charge_and_clock, obs, orient
from .forecast import cast, score
from .witness import follow, rank, scalar


def tracks(edges, hits, near, marks, unit, c):
    rows, n = hits.shape[:2]
    book = {}
    events = {}

    def point(a, b):
        return (a, b) if a < b else (b, a)

    def take(s, h, r, l):
        j = near[h, r]
        k = near[h, l]
        old = edges[s - 1, h, r]
        after = edges[s, h, l]
        if (
            old[10] != 1
            or after[10] != 1
            or min(old[8], 1 - old[8], after[8], 1 - after[8]) < 1.0e-5
        ):
            return
        require(marks[s, h] - marks[s - 1, h] == unit[h], "marks")
        a = edges[s, h, r]
        if l == r:
            if (
                hits[s, h, r]
                or hits[s, j, list(near[j]).index(h)]
                or abs(a[2]) <= 1.0e-4
            ):
                return
            f, b = 1, 1
            legs = [one(a, 1, True)]
        else:
            if min(a[1], after[1], -a[2], after[2]) < 1.0e-4:
                return
            require(abs(a[1] + after[1] - 1) <= 2 * E, "crossing duration")
            f = 1 if j < h else -1
            b = 1 if h < k else -1
            legs = [one(a, -1), one(after, 1)]
            require(legs[0][1] == legs[1][1], "cross")
        R = np.array([obs(v) for v in a[17:]]).reshape(3, 3) * orient(f)[:, None]
        key = (s, point(h, j))
        require(key not in book, "double use")
        book[key] = (s + 1, point(h, k))
        events[key] = (R, b, legs, old, after)
        c["through" if l != r else "same"] += 1

    for s, h, r in np.argwhere(hits):
        if s < 2:
            continue
        row = edges[s, h, :, 0]
        if row[r] != 1 or sum(row) != 2:
            continue
        l = next(t for t, x in enumerate(row) if t != r and x == 1)
        take(s, h, r, l)
    for s, h, r in np.argwhere(
        (edges[:, :, :, 0] == 1) & (near > np.arange(n)[:, None])
    ):
        if s >= 2:
            take(s, h, r, r)
    return book, events


def measure(edges, hits, near, marks, unit, c, dist):
    rows = len(edges)
    book, events = tracks(edges, hits, near, marks, unit, c)
    low = 0
    high = math.inf
    example = forecast = None
    starts = []
    by_pair = defaultdict(list)
    for start in book:
        key = start
        seq = []
        while key in book and len(seq) < 3:
            seq.append(events[key])
            key = book[key]
        if len(seq) < 3:
            continue
        c["three"] += 1
        solo = all(len(v[2]) == 1 for v in seq)
        if solo:
            if key not in book or len(events[key][2]) != 1:
                continue
            seq.append(events[key])
            key = book[key]
            c["wholes"] += 1
        c[scalar(seq)] += 1
        z = decode(seq)
        if z is None:
            continue
        c["finite"] += 1
        report = charge_and_clock(z, seq)
        if report is None:
            continue
        mu, valid, wrong, miss = report
        c["strong"] += 1
        c["consistent"] += int(valid)
        c["whole_ok"] += int(solo and valid)
        c["whole_strong"] += int(solo)
        s, peer = key
        if valid:
            by_pair[start[1]].append((start[0], s, z[1:]))
        if valid and mu.h < 1 and s < rows:
            starts.append((key, mu, seq[0][2][0][1]))
        if s < rows:
            c["another"] += 1
            pred = cast(
                z,
                seq,
                edges[s - 1],
                edges[s, :, :, 14],
                edges[s, :, :, 17:],
                near,
                peer,
                c,
            )
            if pred is not None:
                result = score(pred, edges[s - 1], edges[s], near, c)
                result["mark"] = int(marks[s, peer[0]])
                result["home"] = int(peer[0])
                if forecast is None or forecast["to"] is None:
                    forecast = result
        c["plain_miss"] += int(wrong > 0)
        c["naive_miss"] += int(miss > 0)
        c["two"] += int(honest(z[1], 0.001) and honest(z[2], 0.001))
        low = max(low, mu.l)
        high = min(high, mu.h)
        if example is None or (not example["four"] and len(seq) == 4):
            t, (a, b) = start
            example = dict(
                pair=[int(a), int(b)],
                mark=int(marks[t - 1, a]),
                four=len(seq) > 3,
                weight=mu.values(),
                quantities=[v.values() for v in z],
                valid=bool(valid),
            )
    return (
        dict(
            largest_lower=low,
            smallest_upper=high,
            example=example,
            forecast=forecast,
            rank=rank(by_pair, marks),
            later=follow(book, events, starts, marks, dist),
        )
        if example
        else None
    )


def records(info, tape, width=WIDTH):
    lab = tape["lab"]
    rows, n, _ = lab.shape
    out = dict(rows=rows)
    if rows < 4:
        return out, None
    near, rev, where, dist = align(info, lab, width)
    if dist is None:
        return out, None
    where = np.vstack([(lab[:, :, -width] == 0).argmax(0), where])
    here = np.arange(n)
    marks = lab[where, here, -width]
    unit = lab[:, :, OTHER].max(0) - lab[:, :, OPEN].max(0)
    require(np.all(np.diff(marks[1:], axis=0) == unit), "gain")
    panel = lab[where, here, -width + 1 :] * 1.0e-6
    edges = panel[:, :, 5 : WIDTH - 1].reshape(rows, n, 3, N)
    other = edges[:, near, rev].copy()
    other[:, :, :, [2, 3, 9, 14, 15]] *= -1
    require(np.array_equal(edges, other), "two sides")
    hits = panel[:, :, 2:5]
    pop = panel[:, :, 0]
    q = panel[:, :, 1]
    lhs = np.diff(q, axis=0, prepend=np.zeros((1, n)))
    require(
        np.max(abs(lhs - (edges[:, :, :, 9] - edges[:, :, :, 3]).sum(2))) <= 6 * E,
        "charge",
    )
    require(
        np.max(abs(edges[:, :, :, 14] - edges[:, :, :, 15] - edges[:, :, :, 3]))
        < 3 * E,
        "reading",
    )
    births = np.abs(edges[:, :, :, 9]).sum((1, 2))
    require(max(abs(births.cumsum() - pop.sum(1))) <= n * E, "pop")
    # Total output power rises only by paid work plus the two strict drops.
    i, k = np.where(here[:, None] < near)
    bank = edges[:, i, k]
    # Each pair must correspond to the same signed balancing event.
    jobs = np.array([[info["partners"][a].index(b) for b in near[a]] for a in here])
    codes = (
        sphere._codes(info)
        .reshape(n, rows, 3)
        .transpose(1, 0, 2)
        .astype(int)[where, here]
    )
    before = codes[:, i, jobs[i, k]] // 27
    partner = codes[:, i, jobs[i, k]] // 9 % 3
    require(
        np.array_equal(
            bank[:, :, 9], np.where(abs(before - partner) == 2, before - 1, 0)
        ),
        "birth",
    )
    # Independent estimate on the parent's ordinary noisy electric meter.
    close = tape["close"][where[:, i], memory.chart(info)[2][i, k]]
    dp = q[:, i] - q[:, near[i, k]]
    stock = codes[:, :, -1] // 3 % 3 - np.asarray(info["initial_loads"], int)
    norm = (q * q).sum()
    if norm > 0:
        out["slope"] = float(((dp * close).sum() - (stock * q).sum()) / norm)
        out["noise_scale"] = float(np.sqrt(3 * (dp * dp).sum()) / norm)
    work = ((bank[:, :, 14] ** 2 - bank[:, :, 15] ** 2) / 2).sum(1)
    power = bank[:, :, 11].sum(1)
    require(
        max(abs(np.diff(power, prepend=0.0) - work - births / 2))
        < max((E * (abs(bank[:, :, 14]) + abs(bank[:, :, 15]) + 2 + E)).sum(1)),
        "debit",
    )
    c = Counter(born=int(births.sum()), arrivals=int(hits[2:].sum()))
    return out, (edges, hits, near, marks, unit, c, dist, rev, panel[:, :, WIDTH - 1 :])


def read(info, tape, name, arm):
    out, data = records(info, tape)
    if data is None:
        return out, {}
    edges, hits, near, marks, unit, c, dist, _, _ = data
    out.update(
        estimate=measure(edges, hits, near, marks, unit, c, dist), counts=dict(c)
    )
    return out, {}


if __name__ == "__main__":
    root = Path(sys.argv[1])
    path = Path(__file__).with_name("manifests.json")
    pins = json.loads(path.read_bytes())
    for panel in sys.argv[2:] or PANELS:
        data = {}
        for name in ("spindle", "loom"):
            fingerprint = sha256(
                (root / panel / name / "manifest.json").read_bytes()
            ).hexdigest()
            print(
                panel,
                name,
                fingerprint,
                "original" if fingerprint == pins[panel][name] else "different replay",
                flush=True,
            )
        for name, key, spec, a, b in delivered(
            root / panel, LAW, settings(panel), read
        ):
            print(name, key, a["rows"], a.get("counts", {}).get("hit"), flush=True)
            data[name + key] = a
        (root / panel / "projection.json").write_text(
            json.dumps(data, indent=2, allow_nan=False)
        )
