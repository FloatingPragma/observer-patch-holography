"""First-departure and cap measurements from the two delivered writes."""

from collections import Counter
import json
import sys
import numpy as np

from ..caps import read as cap
from . import forecast as f, packet, settle as s

HERE = s.HERE


def flow(row):
    a, b = f.PAIRS.T

    def gain(i, j):
        loc = row["lab"][i] == j[:, None]
        if np.any(loc.sum(1) != 1):
            raise ValueError("missing slot")
        words = row["words"][i, loc.argmax(1)].astype(int)
        return words // 3 % 3 - words // 27

    d = gain(a, b)
    np.testing.assert_array_equal(d, -gain(b, a))
    return d


def departure(before, reply, forecast):
    state = before["words"][:, -1] // 3 % 3
    w = reply["words"].astype(int)
    np.testing.assert_array_equal(w[:, 0] // 27, state)
    np.testing.assert_array_equal(w[:, 1:] // 27, w[:, :-1] // 3 % 3)
    lo, hi = reply["lo"], reply["hi"]
    if not np.isfinite([lo, hi]).all() or np.any(lo == hi):
        raise ValueError("invalid offer")
    out = []
    pattern = 0
    for j, (h, plan) in enumerate(zip(s.HOMES, forecast, strict=True)):
        if reply["lab"][h].tolist() != plan["order"]:
            raise ValueError("wrong predicted order")
        offers = []
        for i, edge in enumerate(np.flatnonzero(np.any(f.PAIRS == h, axis=1))):
            pattern += int(lo[edge] > hi[edge]) << (3 * j + i)
        for k in plan["order"]:
            e = f.rank(h, k)
            wins = (lo[e] > hi[e]) == (h < k)
            offers.append(wins == (state[h] == 0))
        prediction = offers.index(True) if any(offers) else 3
        change = np.flatnonzero(w[h] // 27 != w[h] // 3 % 3)
        slot = int(change[0]) if len(change) else 3
        if np.any(w[h, : slot + 1] // 9 % 3 != 1) or prediction != slot:
            raise ValueError("missing isolation or bad split")
        out.append(plan["order"][slot] if slot < 3 else h)
    return tuple(out), pattern


def band(first):
    faces = f.sphere.sphere(1)
    return cap.moments(
        dict(
            faces=faces.tolist(),
            neighbors=f.NEIGHBORS,
            level=1,
            partners=first["lab"].tolist(),
        )
    )


def measurements(row, reply, arm, q, g):
    strict = s.prepare.source(f.PATTERN, arm)
    donor = np.zeros_like(strict)
    for h, m, sign in zip(s.HOMES, s.DONORS, (q, -q), strict=True):
        donor[f.rank(h, m)] = sign * (1 if h < m else -1)
    observed = flow(row)
    np.testing.assert_array_equal(observed, strict + donor)
    source = (observed - donor) @ g
    axis = s.prepare.source(f.PATTERN, "pm") @ g
    axis /= np.linalg.norm(axis)
    y = (reply["lo"] + reply["hi"]) / 2
    z = (y - donor) @ g
    return [
        float(source @ axis),
        float(z @ axis),
        float(source @ source / 12),
        float((observed @ g) @ (observed @ g) / 12),
    ]


def statistic(a, b):
    # Inward with both probes (or with exactly one), for local probabilities a,b.
    return np.array([a, b, a * b, a + b - 2 * a * b])


def read(section):
    before = packet.read(section)
    replies = packet.read(section, True)
    original = packet.read("free")
    locked = json.loads((HERE / "forecast.json").read_bytes())
    if locked != f.report():
        raise ValueError("changed prediction")
    g = band(next(iter(before.values())))
    raw = {}
    destinations = {}
    signals = {}
    for k, (seed, q, arm, bits) in s.book(section).items():
        name = f"{seed}_{q}_{arm}"
        pre = before[k]
        for field in pre:
            np.testing.assert_array_equal(pre[field], original[name][field])
        forecast = locked["rows"][name]
        dest, pattern = departure(pre, replies[k], forecast)
        if bits is not None and bits != pattern:
            raise ValueError("wrong assigned signs")
        signal = measurements(pre, replies[k], arm, q, g)
        if name in signals:
            np.testing.assert_allclose(signals[name], signal, rtol=0, atol=1e-10)
        signals[name] = signal
        destinations.setdefault(name, Counter())[dest] += 1
        group = raw.setdefault((seed, q, bits), {})
        group[arm] = dest
    for block in raw.values():
        pp, pm, mp, mm = map(block.get, s.ARMS)
        if pp[0] != pm[0] or mp[0] != mm[0] or pp[1] != mp[1] or pm[1] != mm[1]:
            raise ValueError("remote effect on first departure")
    values = {}
    controls = {}
    for name, hist in destinations.items():
        seed, q, arm = name.split("_")
        plan = locked["rows"][name]
        probs = [
            dict(zip(r["order"] + [h], (4, 2, 1, 1), strict=True))
            for r, h in zip(plan, s.HOMES, strict=True)
        ]
        expect = {
            (i, j): x * y for i, x in probs[0].items() for j, y in probs[1].items()
        }
        if section != "free" and hist != expect:
            raise ValueError("wrong joint destinations")
        y = sum(
            n * statistic(int(a == 45), int(b == 10)) for (a, b), n in hist.items()
        ) / sum(hist.values())
        p = statistic(*(r["entry"] / 8 for r in plan))
        values.setdefault(seed + "_" + q, {})[arm] = np.array([p, y])
        if section != "free":
            controls[name] = dict(
                first=probs[0],
                second=probs[1],
                joint=[[i, j, hist[i, j]] for i, j in sorted(expect)],
            )
    summary = {}
    for q in (1, -1):
        selected = {k: v for k, v in values.items() if k.endswith("_" + str(q))}
        stats = {
            arm: np.mean([row[arm] for row in selected.values()], axis=0)
            for arm in s.ARMS
        }
        source = {}
        for arm in s.ARMS:
            x = [signals[k + "_" + arm] for k in selected]
            source[arm] = np.mean(x, axis=0).tolist()
        low = (stats["pp"] + stats["mm"]) / 2
        high = (stats["pm"] + stats["mp"]) / 2
        if (
            np.max(abs((high - low)[:, :2])) > 1e-12
            or np.min((high - low)[:, 2]) < -1e-12
        ):
            raise ValueError("bad interaction")
        summary[str(q)] = dict(
            backgrounds=len(selected),
            arms={k: v.tolist() for k, v in stats.items()},
            same=low.tolist(),
            opposite=high.tolist(),
            contrast=(high - low).tolist(),
            cost=source,
            se=float(np.sqrt(3 / len(selected))),
        )
    m = json.loads((packet.VIEW / section / "manifest.json").read_bytes())
    lengths = [x["writes"] for x in m["cases"].values()]
    return dict(
        receipt=s.digest(packet.VIEW / section / "manifest.json"),
        trials=len(before),
        active_writes=sum(lengths),
        minimum=min(lengths),
        maximum=max(lengths),
        matched_quartets=len(raw),
        summary=summary,
        destinations=controls,
    )


def report():
    return {name: read(name) for name in ("free", "all")}


if __name__ == "__main__":
    if sys.argv[1:] not in ([], ["reverse"]):
        raise SystemExit("usage: read [reverse]")
    out = report() if len(sys.argv) == 1 else read("reverse")
    print(json.dumps(out, indent=1, allow_nan=False))
