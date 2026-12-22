"""One-way prediction and signed reserve crossings in the same 512 echo journals."""

from collections import Counter
from functools import cache
from hashlib import sha256
import json
from pathlib import Path
import sys

import numpy as np

from ... import candidate as law
from . import archive

PIN = "3e65196da99e78be606ca63aeea9f85ec434c92df250b8bdad55007f1d8a7a6c"
OUT = Path(__file__).with_suffix(".json")
MODES = ("all", "kept", "approved")
CAP = 24
N = 20
FULL = (1 << N) - 1


@cache
def design():
    pairs, boundary, book = archive.layout()
    mesh, D, C = law.graph()
    assert pairs == mesh.pair.tolist()
    assert law.OFFER_WEIGHTS == (0.65, 0.25, 0.1)
    faces = [book[1, i, 0] for i in range(12)]
    assert [list(np.flatnonzero(c)) for c in C.T] == boundary
    assert not (D @ C).any()
    # Independently fix each orientation with its lowest edge positive.
    C = C * np.array([int(c[k[0]]) for c, k in zip(C.T, boundary, strict=True)])
    groups = {k: (tuple(v), sum(1 << h for h in v)) for k, v in book.items()}
    signs = [tuple((int(i), int(c[i])) for i in np.flatnonzero(c)) for c in C]
    loops = [tuple(int(c[i]) for i in k) for c, k in zip(C.T, boundary, strict=True)]
    dist = np.where(D @ D.T == -1, 1, 99)
    np.fill_diagonal(dist, 0)
    for j in range(N):
        dist = np.minimum(dist, dist[:, j, None] + dist[j, None, :])
    shells = dist[0, 1:]
    assert np.bincount(shells).tolist() == [0, 3, 6, 6, 3, 1]
    return pairs, faces, groups, signs, loops, shells


def front():
    """First return probability by reversing the one-way first-question test."""
    pairs, faces, _, _, _, shells = design()
    # Incidence weights in 240ths. Stop at the next *raw* 0 question.
    levels = [{} for _ in range(N + 1)]
    away = []
    for group in pairs + faces:
        mask = sum(1 << h for h in group)
        w = 6 if len(group) == 2 else 5
        thin = w * 0.6 ** len(group)
        if 0 in group:
            levels[len(group)][mask] = (w / 33, thin / 33)
        else:
            away.append((mask, w, thin))
    probs = [[0.0] * N for _ in range(2)]
    for level in levels:
        for mask, (a, b) in level.items():
            cut = [(mask | g, w, r) for g, w, r in away if mask & g and g & ~mask]
            u = a / (33 + sum(w for _, w, _ in cut))
            v = b / (33 + sum(r for _, _, r in cut))
            for h in range(N):
                if mask >> h & 1:
                    probs[0][h] += 33 * u
                    probs[1][h] += 33 * v
            for n, w, r in cut:
                table = levels[n.bit_count()]
                x, y = table.get(n, (0, 0))
                table[n] = (x + w * u, y + r * v)
        level.clear()
    np.testing.assert_allclose(
        [p[0] for p in probs], [1, (18 * 0.6**2 + 15 * 0.6**5) / 33], rtol=0, atol=1e-11
    )
    out = []
    for p in probs:
        means = [float(np.mean(np.array(p[1:])[shells == k])) for k in range(1, 6)]
        np.testing.assert_allclose(
            np.array(means)[shells - 1], p[1:], rtol=0, atol=1e-11
        )
        out.append(means)
    return out


def timings(rows, mode):
    # Each home initially has only its own origin. A return may use
    # a newly reached relay's identity on a strictly later contact.
    origins = [1 << h for h in range(N)]
    back = [0] * N
    questions = ready = 0
    h1 = [0] * N
    t = [0] * N
    ticks = [-1] * N
    for actors, group, m, k in rows:
        at_zero = group & 1
        if at_zero:
            assert actors[0] == 0
            questions += 1
            ready += m & 1
        if mode != 0 and (k if mode == 1 else m) != (1 << len(actors)) - 1:
            continue
        before = origins[0]
        old = back[0]
        forward = reply = 0
        for i in actors:
            forward |= origins[i]
            reply |= back[i]
            if origins[i] & 1:
                reply |= 1 << i
        for i in actors:
            origins[i] = forward
            back[i] = reply
        if at_zero:
            # 0's own origin is outside the 19 comparisons.
            for bits, clock in ((forward & ~before, h1), (reply & ~old & ~1, t)):
                while bits:
                    j = (bits & -bits).bit_length() - 1
                    clock[j] = questions
                    if clock is t:
                        ticks[j] = ready
                    bits &= bits - 1
            if reply == FULL:
                break
    assert all(1 <= h1[j] <= t[j] and t[j] >= 2 for j in range(1, N))
    return h1[1:], t[1:], ticks[1:]


def record(h, stats, examples):
    _, _, groups, signs, loops, _ = design()
    clocks = [0] * N
    ticks = [0] * N
    prev = [None] * 12
    flow = [[] for _ in range(12)]
    rows = []
    for kind, i, j, m, k, out, b, a, _ in h["packets"][h["start"] :]:
        actors, group = groups[kind, i, j]
        rows.append((actors, group, m, k))
        for slot, owner in enumerate(actors):
            clocks[owner] += 1
            ticks[owner] += (m >> slot) & 1
        if kind == 2 and out == "transferred":
            # + direction enters the lower numbered home.
            f = 2 * j - 1
            assert a["reserve2"][0] - b["reserve2"][0] == f
            for face, c in signs[i]:
                flow[face].append(
                    [actors[j], actors[1 - j], c * f, [clocks[x] for x in actors]]
                )
        if kind != 1:
            continue
        assert out in ("stable", "waiting") and b["electric"] == a["electric"]
        rho = sum(x * y for x, y in zip(loops[i], b["electric"], strict=True))
        assert abs(rho) <= 1
        reading = [rho, m, [clocks[x] for x in actors], [ticks[x] for x in actors]]
        if prev[i] is not None:
            delta = rho - prev[i][0]
            net = sum(t[2] for t in flow[i])
            assert delta == 0
            stats["pairs"] += 1
            stats["paid"] += int(bool(flow[i]))
            if net:
                stats["different"] += 1
                stats["positive" if net > 0 else "negative"] += 1
                stats["written" if rho else "blank"] += 1
                if m == prev[i][1] == 31:
                    stats["unanimous"] += 1
                    key = "plus" if net > 0 else "minus"
                    if key not in examples and len(flow[i]) == 1:
                        examples[key] = dict(
                            launch=h["key"],
                            face=i,
                            homes=actors,
                            first=prev[i],
                            second=reading,
                            payments=flow[i],
                        )
        prev[i] = reading
        flow[i] = []
    assert clocks[0] >= CAP and h["delivery"] == 5
    return [timings(rows, mode) for mode in range(3)]


def summarize(data, keep, forecast=None):
    _, _, _, _, _, shells = design()
    # Use one home at a time before averaging over its ring, never
    # treating a cluster of echoes as independent launches.
    h, t, r = data.transpose(1, 0, 2)

    def cdf(arr):
        return np.array([(arr <= s).mean(axis=0) for s in range(CAP + 1)])

    H = cdf(h[keep])
    mass = np.diff(H, axis=0, prepend=0)
    pred = np.array(
        [sum(mass[j] * H[i - j] for j in range(i + 1)) for i in range(CAP + 1)]
    )
    obs = cdf(t[~keep])

    def ring(x):
        return [round(float(x[..., shells == i].mean()), 9) for i in range(1, 6)]

    def count(x):
        return [int(x[:, shells == i].sum()) for i in range(1, 6)]

    result = dict(
        one=count(h == 1),
        two=count(t == 2),
        zero_ticks=count(r == 0),
        test=[
            dict(q=i, pred=ring(pred[i]), observed=ring(obs[i]))
            for i in (2, 4, 8, 12, 24)
        ],
        max_abs=round(float(max(abs(v) for row in pred - obs for v in ring(row))), 9),
    )
    if forecast is not None:
        result["theory_h1"] = np.round(forecast, 12).tolist()
        result["theory_t2"] = np.round(np.square(forecast), 12).tolist()
        result["expected_two"] = np.round(
            np.square(forecast) * np.bincount(shells)[1:] * len(h), 5
        ).tolist()
        result["cluster_se"] = [
            round(
                float(
                    (t[:, shells == i] == 2).mean(axis=1).std(ddof=1) / len(h) ** 0.5
                ),
                9,
            )
            for i in range(1, 6)
        ]
    return result


def measure():
    assert sha256(archive.PIN.read_bytes()).hexdigest() == PIN
    stats = Counter()
    examples = {}
    data = []
    keys = []
    for h in archive.journal():
        data.append(record(h, stats, examples))
        keys.append(h["key"])
    assert len(keys) == 512 and len(examples) == 2
    a = np.array(data)
    train = np.array(keys)[:, 2] < 64
    assert train.sum() == 256
    whole, thin = front()
    results = {
        mode: summarize(a[:, i], train, p)
        for i, (mode, p) in enumerate(zip(MODES, (whole, thin, None), strict=True))
    }
    mixed = np.where((np.array(keys)[:, 0] == 1)[:, None, None], a[:, 0], a[:, 1])
    results["mixed"] = summarize(mixed, train)
    results["mixed"]["theory_gap"] = np.round(
        ((np.array(whole) - np.array(thin)) / 2) ** 2, 12
    ).tolist()
    return json.loads(
        json.dumps(dict(times=results, flux=dict(stats), examples=examples))
    )


def verify(write=False):
    if not __debug__:
        raise RuntimeError("Enable the archive checks")
    result = measure()
    if write and not OUT.exists():
        with OUT.open("x") as f:
            json.dump(result, f, indent=2)
            f.write("\n")
    assert result == json.loads(OUT.read_text())
    return result


if __name__ == "__main__":
    print(json.dumps(verify(sys.argv[1:] == ["--record"])["flux"]))
