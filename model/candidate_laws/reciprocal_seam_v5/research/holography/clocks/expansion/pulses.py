"""A discarded local load reading as a message. Exact dyadic release on two v5 paths."""

import argparse
import functools
import json
import operator
from bisect import bisect_left
from itertools import permutations
from pathlib import Path

import numpy as np
from model.candidate_laws.reciprocal_seam_v5 import dynamics as v5

from ...receivers import stream

HERE = Path(__file__).resolve().parent
PATHS = [
    [1597150796, 1597150785, 1597151106, 1597151118, j, k, 1597151114]
    for j, k in [(1597151119, 1597151117), (1597151113, 1597151115)]
]
STATIONS = {"L": 0, "C": 3, "R": 6}
SCALE = 10**12
REPEAT = 512
EARLY = 16
PROFILE = list(range(1, 25)) + list(range(60, 72)) + list(range(524, 540))


def extract(folder):
    """Spot read the named rows. The campaign audit holds the full input hashes."""
    info = stream.read_verified("manifest.json", stream.PIN, stream.ROOT)
    stream.read_verified("manifest.json", stream.PIN, folder)

    def get(name, dtype, n):
        file = folder / "material" / name
        m = info["files"][stream.SLICE + "/material/" + name]
        assert file.stat().st_size == m["bytes"]
        return np.memmap(file, mode="r", dtype=dtype).reshape(-1, n)

    keys = get("keys.u64", "<u8", 1).ravel()
    peers = get("neighbors.u32", "<u4", 3)
    rows = get("rows.u8", "u1", 48)
    report = {}
    for site in sorted(set(functools.reduce(operator.iadd, PATHS, []))):
        i = bisect_left(keys, site)
        assert int(keys[i]) == site
        details = {}
        for slot, j in enumerate(peers[i]):
            if j < len(keys) and int(keys[j]) in functools.reduce(
                operator.iadd, PATHS, []
            ):
                details[str(int(keys[j]))] = [
                    slot,
                    int(rows[i, 4 + slot]) >> 4,
                    int.from_bytes(rows[i, 8 + 2 * slot : 10 + 2 * slot], "little"),
                ]
        report[str(site)] = {
            "row": i,
            "ballot": str(int.from_bytes(rows[i, 14:22], "little")),
            "slots": details,
        }
    return {"manifest": stream.PIN, "campaign": stream.JOB, "records": report}


def path(report, guide):
    assert report["manifest"] == stream.PIN and report["campaign"] == stream.JOB
    stream.read_verified("manifest.json", stream.PIN, stream.ROOT)
    keys = PATHS[guide]
    selected = [report["records"][str(k)] for k in keys]
    depth = []
    for i in range(6):
        a = selected[i]["slots"][str(keys[i + 1])]
        b = selected[i + 1]["slots"][str(keys[i])]
        assert a[1] < 3 and b[1] < 3 and a[2] == b[2] > 0
        depth.append(a[2])

    def rank(i):
        return sorted([int(h["ballot"]) for h in selected[i : i + 2]], reverse=True)

    edges = sorted(range(6), key=rank, reverse=True)
    for i in range(5):
        assert depth[i] != depth[i + 1]
        assert (depth[i] < depth[i + 1]) == (edges.index(i) < edges.index(i + 1))
    return edges


def check_launch(edges):
    """The two unread, equally weighted alternatives remain on distinct tapes."""
    assert edges.index(1) < edges.index(0)
    initial = v5.primary([4] + [0] * 6, [(i, i + 1) for i in edges], [0] * 6)
    assert len(initial) == 2 and len({tape for w, e, tape in initial}) == 2
    assert {w.index(4) for w, e, tape in initial} == {0, 1}
    assert all(
        not any(e) and abs(abs(z) ** 2 - 0.5) < 1e-12
        for (w, e, tape), z in initial.items()
    )


def marks(edges, right=True):
    """One-sided end contacts. At the centre mark the right contact or the last."""
    return {i: edges.index(j) + 1 for i, j in zip("LCR", [0, 3, 5], strict=True)} | (
        {} if right else {"C": max(edges.index(2), edges.index(3)) + 1}
    )


def tick(cut, name, age):
    return (age - 1) * 6 + cut[name]


def step(z, edge):
    """Adjacent swap exponential. Both integer columns acquire denominator 2."""
    a, b = z[edge : edge + 2]
    r, i = a
    s, j = b
    out = [(x * 2, y * 2) for x, y in z]
    out[edge] = (r + i + s - j, i - r + j + s)
    out[edge + 1] = (s + j + r - i, j - s + i + r)
    return out


def follow(edges, T, start):
    z = [(int(i == start), 0) for i in range(7)]
    yield z
    for t in range(T):
        z = step(z, edges[t % 6])
        yield z


def run(edges, times):
    selected = {}
    frames = [follow(edges, max(times), i) for i in (0, 1)]
    for t, z in enumerate(zip(*frames, strict=True)):
        if t in times:
            selected[t] = z
    return selected


def terminal(z, j):
    return sum(a[j][0] ** 2 + a[j][1] ** 2 for a in z)


def reported(top, t):
    """Exact round to the nearest 10^-12, ties up. One half per unread tape."""
    assert 0 <= top <= 1 << (2 * t + 1)
    return (SCALE * top + (1 << (2 * t))) >> (2 * t + 1)


def response(edges, current, s, t, i, j):
    """Return free and dephased terminal loads, and the squared transfer numerator."""
    baseline = terminal(current[t], j)
    if t <= s:
        return baseline, baseline, 0
    out = []
    v = [(int(i == x), 0) for x in range(7)]
    for k in range(s, t):
        v = step(v, edges[k % 6])
    u, w = v[j]
    for a, b in zip(current[s], current[t], strict=True):
        r, h = a[i]
        p, q = r * u - h * w, r * w + h * u
        x, y = b[j]
        out.append(p * p + q * q + (x - p) ** 2 + (y - q) ** 2)
    return baseline, sum(out), u * u + w * w


def profile(edges, current, right=True):
    cut = marks(edges, right)
    return {
        name: [
            reported(terminal(current[tick(cut, name, n)], j), tick(cut, name, n))
            for n in PROFILE
        ]
        for name, j in STATIONS.items()
    }


def shifts(a, b):
    """Use only undisturbed local readings at labels 4 through 19."""

    def match(name, lag):
        error = max(abs(a[name][n - 1] - b[name][n - 1 + lag]) for n in range(4, 20))
        assert error == 0 or error > SCALE // 8
        return error == 0

    return {i: [k for k in range(-3, 4) if match(i, k)] for i in STATIONS}


def first(probes):
    """Decode a change from the two rounded terminal records."""
    for n, (a, b) in enumerate(probes):
        if abs(a - b) > 2:
            return n
    raise ValueError("no resolved communication")


def scan(edges, current, right, offsets):
    cut = marks(edges, right)
    trials = []
    ages = [EARLY, EARLY + REPEAT]
    for source, receiver in permutations("LCR", 2):
        extra = {"RL": [EARLY + 1, EARLY + 2 + REPEAT], "RC": [EARLY + 1 + REPEAT]}.get(
            source + receiver, []
        )
        for m in ages + extra:
            a = m + offsets[source]
            s = tick(cut, source, a)
            obs = []
            for n in range(7):
                t = tick(cut, receiver, a + n)
                free, seen, move = response(
                    edges, current, s, t, STATIONS[source], STATIONS[receiver]
                )
                obs.append([reported(free, t), reported(seen, t)])
                if move:
                    # Every pre-hit is exactly inaccessible in this release.
                    # Reject a vanishing response instead of calling it a delayed hit.
                    assert first(obs) == n
                    break
            assert move and len(obs) > 1
            trials.append({"pair": source + receiver, "launch": a, "loads": obs})
    return trials


def compare(report):
    paths = [path(report, i) for i in range(2)]
    for e in paths:
        check_launch(e)
    times = (
        set(range(6 * 26 + 1))
        | set(range(6 * 59, 6 * 72 + 1))
        | set(range(6 * 523, 6 * 540 + 1))
    )
    currents = [run(e, times) for e in paths]
    configs = {}
    for right in (False, True):
        profiles = [profile(e, d, right) for e, d in zip(paths, currents, strict=True)]
        menus = shifts(*profiles)
        if right:
            assert all(len(v) == 1 for v in menus.values())
            delta = {i: v[0] for i, v in menus.items()}
            for i, k in delta.items():
                for n in (64, 65, 66, 528, 529, 530):
                    assert (
                        profiles[0][i][PROFILE.index(n)]
                        == profiles[1][i][PROFILE.index(n + k)]
                    )
        else:
            delta = dict.fromkeys(STATIONS, 0)
        panels = []
        for g, (e, d) in enumerate(zip(paths, currents, strict=True)):
            panels.append(scan(e, d, right, delta if g else dict.fromkeys(STATIONS, 0)))
        configs["after_right" if right else "after_both"] = {
            "profiles": profiles,
            "shifts": menus,
            "trials": panels,
        }
    return {
        "manifest": stream.PIN,
        "sites": PATHS,
        "edges": paths,
        "scale": SCALE,
        "profile_labels": PROFILE,
        "panels": configs,
    }


def dump(name, obj):
    (HERE / name).write_text(json.dumps(obj, indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--archive", type=Path, help="The downloaded level202-r13952 directory"
    )
    args = parser.parse_args()
    if args.archive:
        dump("contacts.json", extract(args.archive))
    data = json.loads((HERE / "contacts.json").read_text())
    dump("pulses.json", compare(data))
