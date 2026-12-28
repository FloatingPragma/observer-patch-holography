"""Bounds on the ratio of causal separation to a station's shortest tick."""

import gzip
import json
from bisect import bisect_right
from fractions import Fraction
from hashlib import sha256
from pathlib import Path

from ...observer_trials.tickets import checked_prefix, solo_flight
from .receipts import follow

SCALE = 100000
LIMITS = {
    "level1-100": 4704161,
    "twelve": 571911,
    "prefix": 1278763,
    "grant14": 6027511,
    "grant15": 1392622,
    "shared": 6836153,
}


def common_readings(folder, source):
    """Stay before the funding choice. Match all 36 enrolled receipts by ticket."""
    spec = folder.parents[1] / "experiments/flight_kinematics/clock-group.json"
    study = json.loads(spec.read_text(encoding="utf-8"))
    raw = (folder / "reserve-trials.json.gz").read_bytes()
    assert sha256(raw).hexdigest() == study["sourceDigests"]["reserve-trials.json.gz"]
    reserves = json.loads(gzip.decompress(raw))
    assert reserves["root"] == source["root"] and reserves["sink"] == source["sink"]
    trial = source["trials"][14]
    route = solo_flight(trial, source["sink"])
    stop = next(i for i, (e, v, _) in enumerate(route) if (e[0], v) == (19, 8))
    checked_prefix(reserves["cases"]["15"]["prefix"], route[: stop + 1], trial)
    start = max(i for i in range(stop + 1) if route[i][0][0] == 0)
    group = study["closedGroups"]
    homes = {r["station"] for r in group["rows"]}
    prefix = []
    selected = []
    last = {}
    for leg, (issue, v, r) in enumerate(route[start : stop + 1], 1):
        assert r[0] == v
        if v in last:
            assert r[2] == last[v] + 1
        last[v] = r[2]
        prefix.append(v)
        if v in homes:
            selected.append(
                dict(
                    leg=leg,
                    station=v,
                    entry=r[1],
                    credit=r[2],
                    issuer=issue[0],
                    side=issue[3],
                    ordinal=issue[4],
                )
            )
    assert selected == group["receipts"] and len(selected) == 36
    assert len(prefix) == 1976 and len(homes) == 12
    return [e["station"] for e in selected], prefix


def gamma_floor(lower):
    """Common 3+1 Minkowski chart, constant but possibly different periods."""
    return (4 * Fraction(lower, SCALE) ** 2 - 1) / 3


def menus(bank):
    folder = Path(__file__).resolve().parents[2] / "observer_trials" / "data"
    raw = (folder / "isolated-trials.json.gz").read_bytes()
    assert (
        sha256(raw).hexdigest()
        == "5e882e3a6e94d561e2bb4e451e7f9a629a2901751766cbe4f728f0e2864c2258"
    )
    source = json.loads(gzip.decompress(raw))
    assert (
        source["root"]
        == "5f02abd718e2ad8aecf4ffdb4e58e5a4ad38babc0087d705f0b276964a893c23"
    )
    paths = []
    for number, trial in enumerate(source["trials"], 1):
        assert trial["grant"] == number
        path = solo_flight(trial, source["sink"])
        assert path[-1][2] is None
        paths.append([s for _, s, r in path if r is not None])
    assert len(paths) == 32
    yield "level1-100", [follow(bank, bank["records"][100])[0]]
    twelve, prefix = common_readings(folder, source)
    yield "twelve", [twelve]
    yield "prefix", [prefix]
    yield "grant14", [paths[13]]
    yield "grant15", [paths[14]]
    yield "shared", paths


def pack(paths, values):
    # Every consecutive pair at one station is a possible outer tick.
    # dp[j] gives the largest disjoint total from position j to the right tip.
    best = values.copy()
    for path in paths:
        right = [len(path)] * len(path)
        last = {}
        for i in reversed(range(len(path))):
            s = path[i]
            if s in last:
                end = right[i] = last[s]
                dp = [0] * (end - i + 1)
                for k in range(end - 1, i, -1):
                    chosen = dp[k + 1 - i]
                    if right[k] < end:
                        chosen = max(chosen, values[path[k]] + dp[right[k] - i])
                    dp[k - i] = chosen
                best[s] = max(best[s], dp[1])
            last[s] = i
    return best


def check(paths, lower, v, u):
    sites = {s for path in paths for s in path}
    assert set(v) == set(u) == sites
    assert all(type(z) is int and z >= 0 for z in v.values()) and any(v.values())
    assert all(type(z) is int and z > 0 for z in u.values())
    a = pack(paths, v)
    b = pack(paths, u)
    assert all(SCALE * a[s] >= lower * v[s] for s in sites)
    assert all(SCALE * b[s] <= (lower + 1) * u[s] for s in sites)


def panels(paths):
    # Independent forward search. For each inner tick store how many previous
    # ticks end at or before its start. Each panel belongs to just one release.
    for path in paths:
        last = {}
        intervals = []
        ends = []
        for j, s in enumerate(path):
            if s in last:
                a = last[s]
                inner = []
                tips = []
                for left, r, k in intervals[bisect_right(ends, a) :]:
                    if left > a:
                        inner.append((bisect_right(tips, left), k))
                        tips.append(r)
                if inner:
                    yield s, inner
                intervals.append((a, j, s))
                ends.append(j)
            last[s] = j


def search(paths, lower):
    windows = list(panels(paths))

    def advance(x):
        best = x.copy()
        for s, row in windows:
            total = [0]
            current = 0
            for i, k in row:
                if total[i] + x[k] > current:
                    current = total[i] + x[k]
                total.append(current)
            best[s] = max(best[s], current)
        return best

    # Approximate a useful direction by normalized iteration. It is the two
    # integer inequalities checked separately above that certify the answer.
    size = 10**22
    x = {s: size for path in paths for s in path}
    for _ in range(220):
        y = advance(x)
        norm = max(y.values())
        x = {s: (x[s] + y[s] * size // norm) // 2 for s in x}
    v = x.copy()
    u = {s: max(1, n) for s, n in x.items()}
    for _ in range(90):
        a, b = advance(v), advance(u)
        drop = [s for s in v if SCALE * a[s] < lower * v[s]]
        grow = [s for s in u if SCALE * b[s] > (lower + 1) * u[s]]
        if not drop and not grow:
            check(paths, lower, v, u)
            return v, u
        for s in drop:
            v[s] = 0
        if not any(v.values()):
            break
        for s in grow:
            u[s] = (SCALE * b[s] + lower) // (lower + 1)
    raise ArithmeticError("No certificate found")
