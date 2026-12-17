"""Two controls for a monitored neutral signal on the law: home acknowledgements and hidden excursions."""

import argparse
import json
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, pairwise
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from ...... import dynamics
from ......openwave.baryons import guide
from ......openwave.world import fork
from ....receivers import stream

HERE = Path(__file__).resolve().parent
PIN = "fd06d78f89b62c0e0b0a5701e39efa526c5e6f0c09df9a6aa53d887eab015cfb"
RANGE = {3384731: 2, 3384782: 2}
LINE = [3384550, 3384729, 3384731, 3384730, 3384777, 3384782, 3384783, 3384780]


def sources(mounted=False):
    links, _, v = guide.registration()
    pilot = json.loads((guide.HERE / "ruler.json").read_text())
    assert pilot["manifest"] == stream.PIN
    for i, u in enumerate(v):
        assert np.all(abs(np.array(u) - v[4]) == abs(i - 4))
    for trial in pilot["ten"]["trials"]:
        origin = guide.PATH.index(trial["sender"])
        for result in trial["results"]:
            d = abs(guide.PATH.index(result["mirror"]) - origin)
            assert (
                result["joint_first"]
                == result["response_first"]
                == trial["first"] + trial["period"] * d
            )
    ten = [links[i, i + 1] for i in range(9)]
    assert ten == pilot["priorities"] and links[1, 6] == 34
    raw = (HERE / "extend.json").read_bytes()
    assert sha256(raw).hexdigest() == PIN
    ext = json.loads(raw)
    if mounted:
        assert ext == fork.archive.extract(radii=RANGE)
    assert ext["manifest"] == stream.PIN and ext["join"] == fork.archive.assess.HASH
    rows = {r[0]: r for r in ext["rows"]}
    fork.registration()
    for orig in json.loads(fork.DATA.read_text())["rows"]:
        if orig[0] in rows:
            assert rows[orig[0]] == orig
    actual = [ext["base"] + x for x in LINE]
    assert actual[2:6] == [fork.HOMES[j] for j in (2, 0, 1, 3)]
    data = fork.archive.ldc(rows)
    assert len(data["views"]) == 28
    for view in data["views"]:
        diff = np.diff([view[k] for k in actual], axis=0)
        assert np.all(diff == diff[0]) and diff[0].any()
    count = {r[0]: r[2] for r in data["rows"]}
    assert np.all(np.diff([count[k] for k in actual], axis=0) == 1)
    ranks = []
    for a, b in pairwise(LINE):
        t = fork.archive.links(rows[a])[b]
        assert t and t == fork.archive.links(rows[b])[a]
        ranks.append(t)
    return {"guide": (list(guide.PATH), ten), "fork": (actual, ranks)}


def register(names, ranks):
    """Check every full release layer on either incident start and on all waits."""
    edges = sorted(pairwise(range(len(names))), key=lambda ij: ranks[ij[0]])
    s = dynamics.Sector(
        edges, {h: 4 * int(h == 0) for h in range(len(names))}, [0] * len(edges)
    )
    where = [w.index(4) for w in s.words]
    assert not np.any(s.fluxes)
    layers = []
    for layer in s.layers:
        u = expm(-1j * s._generator(layer))
        ref = np.eye(len(names), dtype=complex)
        for k in layer:
            i, j = map(where.index, edges[k])
            ref[i, i] = ref[j, j] = (1 - 1j) / 2
            ref[j, i] = ref[i, j] = (1 + 1j) / 2
        assert np.max(abs(u - ref)) < 1e-14
        layers.append([edges[k][0] for k in layer])
    return layers


def launch(layers, x):
    # Preparation at its left endpoint before the first layer. Keep a positive
    # incoming reading at the first scheduled mark of the source pair.
    mass = F(1)
    for group in layers:
        if x in group:
            return mass
        if x - 1 in group:
            mass /= 2
    raise AssertionError("Inactive source")


def phase(layers, x):
    return next(i for i, L in enumerate(layers) if x in L)


def next_at(layers, x, side):
    """After a recorded outcome on edge x, find the next pulse touching its endpoint."""
    i = phase(layers, x)
    for gap in range(1, len(layers) + 1):
        for y in layers[(i + gap) % len(layers)]:
            if y <= x + side <= y + 1:
                return y, gap
    raise AssertionError("Missing endpoint")


def clock(layers, a, x, b):
    """Exact first-step equations. Values are steps, exit side, local right marks, and echoed home count."""
    n = b - a - 1
    mat = []
    for i in range(a + 1, b):
        row = [F(k == i) for k in range(a + 1, b)]
        rhs = [F(1), F(0), F(i == x, 2), F(0)]
        for side in (0, 1):
            j, gap = next_at(layers, i, side)
            assert j == i + 2 * side - 1
            rhs[-1] += F(gap, 2)
            if j in (a, b):
                rhs[1] += F(j == b, 2)
                while j != x:
                    j, dg = next_at(layers, j, int(j < x))
                    rhs[-1] += F(dg, 2)
            else:
                row[j - a - 1] -= F(1, 2)
        mat.append(row + rhs)
    for j in range(n):
        pivot = mat[j][j]
        mat[j] = [z / pivot for z in mat[j]]
        for i in range(n):
            if i != j:
                mat[i] = [
                    u - mat[i][j] * v for u, v in zip(mat[i], mat[j], strict=True)
                ]
    t, r, k, count = mat[x - a - 1][-4:]
    home = count / len(layers)
    u, v = x - a, b - x
    assert t == u * v and r == F(u, u + v)
    assert 2 * home - (1 - r) * u - r * v == t
    assert k == t / (u + v) and k / r == v and k / (1 - r) == u
    return [a, x, b, int(t), str(r), str(k), str(home)]


def excursion(layers, start, end, marked, limit=1800):
    """One excursion from an observed departure to the next source or end question.
    The exact Gaussian-integer amplitudes or integer masses share a dyadic denominator.
    """
    n = 1 + sum(map(len, layers))
    r = [0] * n
    im = [0] * n
    r[start + int(end > start)] = 1
    back = hit = 0
    scale = 1
    initial = phase(layers, start)
    radix = 2 if marked else 4
    for step in range(1, limit + 1):
        active = layers[(initial + step) % len(layers)]
        for k in (start, end):
            if k in active:
                for h in (k, k + 1):
                    value = r[h] if marked else r[h] ** 2 + im[h] ** 2
                    if k == end:
                        hit += value
                    else:
                        back += value
                    r[h] = im[h] = 0
        survival = scale - back - hit
        assert survival >= 0
        if survival * 10**12 < scale:
            break
        scale *= radix
        back *= radix
        hit *= radix
        rr = [2 * z for z in r]
        ii = [2 * z for z in im]
        for k in active:
            for i, j in ((k, k + 1), (k + 1, k)):
                if marked:
                    rr[i] = r[i] + r[j]
                else:
                    rr[i] = r[i] + im[i] + r[j] - im[j]
                    ii[i] = im[i] - r[i] + im[j] + r[j]
        r, im = rr, ii
    else:
        raise AssertionError("Insufficient exposure")
    assert survival == sum(r) if marked else survival == sum(t * t for t in r + im)
    return F(hit, scale), F(hit + survival, scale), step


def protocol(names, ranks):
    layers = register(names, ranks)
    n = len(ranks)
    turns = [clock(layers, *ix) for ix in combinations(range(n), 3)]
    accepted = {str(x): str(launch(layers, x)) for x in range(1, n - 1)}
    by_width = {}
    for x in range(1, n - 1):
        for y in range(n):
            if x == y:
                continue
            d = abs(x - y)
            m0, m1, tm = excursion(layers, x, y, True)
            c0, c1, tc = excursion(layers, x, y, False)
            assert m0 <= F(1, d) <= m1
            if d <= 3:
                assert c0 <= F(1, d) <= c1
            else:
                assert c0 > F(1, d)
            # Bounds valid for every measured phase of either orientation.
            info = by_width.setdefault(str(d), [0, 10**12, 0, 0, 0])
            info[0] += 1
            info[1] = min(info[1], int(10**12 * c0))
            info[2] = max(info[2], -int((-(10**12) * c1) // 1))
            info[3] = max(info[3], tm)
            info[4] = max(info[4], tc)
    return {
        "names": names,
        "order": ranks,
        "layers": layers,
        "launch_success": accepted,
        "trials": turns,
        "excursions": by_width,
    }


def survey(mounted=False):
    return {
        "manifest_sha256": stream.PIN,
        "extension_sha256": PIN,
        "trial_columns": [
            "left",
            "source",
            "right",
            "mean_steps",
            "right_exit_probability",
            "mean_right_departures_at_source",
            "mean_home_return_count_side_corrected",
        ],
        "excursion_columns": [
            "orientations",
            "unmarked_hit_floor_trillionths",
            "unmarked_hit_ceiling_trillionths",
            "maximum_marked_layers",
            "maximum_unmarked_layers",
        ],
        **{label: protocol(*info) for label, info in sources(mounted).items()},
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--save", action="store_true")
    p.add_argument("--mounted", action="store_true")
    args = p.parse_args()
    s = survey(args.mounted)
    target = HERE / "readings.json"
    if args.save:
        target.write_text(json.dumps(s, indent=2) + "\n")
    else:
        assert s == json.loads(target.read_text())
    for name in ("guide", "fork"):
        print(name, s[name]["layers"], s[name]["excursions"])
