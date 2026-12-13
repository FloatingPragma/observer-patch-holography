"""Which shared charge records can a two-count survey collect?"""

import argparse
from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations, product
import json
from pathlib import Path

import numpy as np
from ..release import read as release

HERE = Path(__file__).resolve().parent
RING = HERE / "ring.json"
OUT = HERE / "readings.json"
S = release.ballots.SUPPORT
X, Y = release.X, release.Y
halo = release.static.leak.halo


def join(*parts):
    return {k: sum((p[k] for p in parts), []) for k in ("faces", "missing")}


def geometry(collider=None):
    original = join(*(json.loads(p.read_bytes()) for p in (halo.PARENT, halo.HALO)))
    ring = json.loads(RING.read_bytes())
    if collider:
        assert halo.archive(original, collider) == ring
        result = json.loads(json.dumps(release.run(collider)))
        assert result == json.loads(release.OUT.read_bytes())
    E, _, C, A, _ = release.static.source.esc.topology(join(original, ring))
    links = release.chart()[0]
    assert len(original["faces"]) == 100 and C.cols == 147
    first = np.array(C[:, :100], int)
    c = np.array(C, int)
    assert all(
        np.count_nonzero(c[i]) == 2 for i in np.flatnonzero(np.any(first, axis=1))
    )
    tested = [E.index(e) for e in links if np.count_nonzero(first[E.index(e)]) == 2]
    assert len(tested) == 321
    return E, C, A, tested


def pulse_sets(E, C, A, tested):
    c = np.array(C, dtype=np.int64)
    a = np.array(A.diagonal(), int).ravel()
    assert all(420 % int(x) == 0 for x in a) and set(a) == {1, 2, 3, 4, 5, 7}
    # 3780 times h^2 C A^-1 C^T, h=1/3.
    w = (c * (420 // a)) @ c.T
    assert np.max(np.abs(w)) <= 840 and len(E) < 700
    e0 = np.eye(len(E), dtype=np.int64)[:, tested]
    e1 = 3780 * e0 - w[:, tested]
    e2 = 3780**2 * e0 - 3 * 3780 * w[:, tested] + w @ w[:, tested]
    peaks = np.maximum.reduce([3780**2 * e0, 3780 * abs(e1), abs(e2)])
    views = []
    for row in peaks.T:
        response = {}
        for i in np.flatnonzero(row):
            for v in E[i]:
                response[v] = max(response.get(v, 0), int(row[i]))
        views.append(response)
    return views


def pairs(high=False, block=()):
    E, D, _, _ = release.chart()
    b = {
        int(i): row for i, row in json.loads(release.ballots.FILE.read_bytes()).items()
    }
    match = []
    for reverse in (False, True):
        home, _ = release.setup(E, D, high, reverse, block)
        match.append(release.service(b, home))
    assert match[0] == match[1] and len(match[0]) == 4
    return match[0]


def counts(T, matching):
    ends = Counter(int(i in T) + int(j in T) for i, j in matching)
    return ends[2], ends[1], ends[0]


def change(T, lo, hi):
    return tuple(a - b for a, b in zip(counts(T, hi), counts(T, lo), strict=True))


def tally(sets, lo, hi):
    diff = Counter()
    keep = []
    for indices, T in sets:
        if S <= T:
            x = change(T, lo, hi)
            diff[x] += 1
            if x[0] > 0:
                keep.append(indices)
    return [[list(k), diff[k]] for k in sorted(diff)], keep


def acquisition(E, views, tested, lo, hi):
    regions = list(map(set, views))
    singles, positive = tally(enumerate(regions), lo, hi)
    assert not positive and sum(n for _, n in singles) == 10
    doubles, successes = tally(
        (
            ((j, k), regions[j] | regions[k])
            for j, k in combinations(range(len(regions)), 2)
        ),
        lo,
        hi,
    )
    assert len(successes) == 8 and sum(n for _, n in doubles) == 3916
    keep = []
    for j, k in successes:
        T = regions[j] | regions[k]
        assert set(X + Y) - T == {1052, 1046}
        assert change(T, lo, hi) == (1, -2, 1)
        assert change(T | {1052, 1046}, lo, hi) == (0, 0, 0)
        assert distance(E, T, 1055, 1047) > 3
        weakest = min(max(views[j].get(v, 0), views[k].get(v, 0)) for v in T)
        keep.append(
            dict(
                launch=[list(E[tested[i]]) for i in (j, k)],
                size=len(T),
                overlap=sorted(regions[j] & regions[k]),
                threshold=str(Q(weakest, 3780**2)),
            )
        )
    j, k = successes[0]
    T = regions[j] | regions[k]
    assert len(T) == min(row["size"] for row in keep) == 96
    assert distance(E, T, 1055, 1047) == 7
    assert distance(E, set(sum(E, ())), 1055, 1047) == 3
    return dict(
        single=singles,
        double=doubles,
        positive=keep,
        group=sorted(T),
        responses=[
            {str(v): str(Q(x, 3780**2)) for v, x in sorted(views[i].items())}
            for i in (j, k)
        ],
    ), T


def distance(E, T, start, end):
    seen = {start}
    for n in range(len(T)):
        if end in seen:
            return n
        seen |= {x if y in seen else y for x, y in E if x in seen or y in seen} & T
    raise AssertionError("disconnected")


def marks(T, matching):
    # Joint reports of partner and charge. No detector reads the collar.
    terms = release.repair_terms(6, 0)
    joint = Counter()
    for word in product(terms, repeat=len(matching)):
        inner, outer = [], []
        for (u, v), z in zip(matching, word, strict=True):
            assert abs(z.amplitude) == Q(1, 2)
            for a, b, x in ((u, v, z.left), (v, u, z.right)):
                (inner if a in T else outer).append((a, b, release.Q[x]))
        joint[tuple(sorted(inner)), tuple(sorted(outer))] += 1

    def bits(table):
        assert len(set(table.values())) == 1 and sum(table.values()) == 256
        assert len(table).bit_count() == 1
        return len(table).bit_length() - 1

    a, b = Counter(), Counter()
    for (x, y), w in joint.items():
        a[x] += w
        b[y] += w
    i, o, z = bits(a), bits(b), bits(joint)
    assert z == 4 and counts(T, matching) == (z - o, i + o - z, z - i)
    return (
        dict(
            full_inside=i,
            private_inside=z - o,
            shared=i + o - z,
            private_outside=z - i,
            joint_words=len(joint),
        ),
        set(a),
        set(b),
    )


def check_launch(E):
    links, D, _, _ = release.chart()
    path = release.static.source.path(1073, 1064, E, range(len(E)))
    assert (1064, 1067) not in [E[i] for i in path]
    prep = path + path[-2::-1]
    spots = [E.index(e) for e in ((916, 919), (1064, 1067))]
    b = {
        int(i): row for i, row in json.loads(release.ballots.FILE.read_bytes()).items()
    }
    for high, reverse in product((False, True), repeat=2):
        home, _ = release.setup(links, D, high, reverse)
        used = set(sum(release.service(b, home), ()))
        assert not used & {916, 919, 1064, 1067, 1073}
        initial = {v: home.get(v, 0) for v in sorted(set(sum(E, ())))}
        _, ready, tags = release.static.source.stroke(initial, E, prep)
        assert all(tags[i] == i for i in tags if i not in {1073, 1064})
        for j, (opening, v) in enumerate(((initial, 3 if high else 4), (ready, -1))):
            jump, _, _ = release.static.source.stroke(opening, E, (spots[j],))
            assert jump[spots[j]] == v and jump.dot(jump) == v * v
    return [list(E[i]) for i in prep]


def masks(lo, hi):
    rows = []
    for nx, ny in product(range(1, len(X) + 1), range(1, len(Y) + 1)):
        T = S | set(X[:nx]) | set(Y[:ny])
        a, b, c = change(T, lo, hi)
        even = int(nx % 2 == 0) + int(ny % 2 == 0)
        odd = int(nx < len(X)) + int(ny < len(Y)) - even
        assert (a, b, c) == (-even, even - odd, odd)
        rows.append([nx, ny, a, b, c])
    extra = sorted(set(X + Y) - S)
    whole = []
    for mask in product((0, 1), repeat=len(extra)):
        T = S | {j for j, flag in zip(extra, mask, strict=True) if flag}
        a, b, c = change(T, lo, hi)
        assert 2 * a + b == -int(X[-1] not in T) - int(Y[-1] not in T)
        whole.append((a, b, c))
    return dict(
        prefixes=rows,
        arbitrary=[[list(k), v] for k, v in sorted(Counter(whole).items())],
    )


def run(collider=None):
    E, C, A, J = geometry(collider)
    lo, hi = pairs(), pairs(True)
    survey, T = acquisition(E, pulse_sets(E, C, A, J), J, lo, hi)
    low, l0, r0 = marks(T, lo)
    high, l1, r1 = marks(T, hi)
    assert l0.isdisjoint(l1) and r0.isdisjoint(r1)
    assert pairs(False, (1042, 936)) == hi
    assert marks(T, pairs(False, (1042,)))[0] == high
    assert marks(T, pairs(False, (936,)))[0] == low
    wide = T | {1052, 1046}
    assert marks(wide, lo)[0] == marks(wide, hi)[0]
    source = json.loads(release.OUT.read_bytes())
    return dict(
        **{
            k: source[k]
            for k in ("release", "run", "lead", "manifest_sha256", "blocks")
        },
        ballots=sha256(release.ballots.FILE.read_bytes()).hexdigest(),
        ring_sha256=sha256(RING.read_bytes()).hexdigest(),
        contacts=len(J),
        staging=check_launch(E),
        survey=survey,
        low=low,
        high=high,
        completed=marks(wide, hi)[0],
        masks=masks(lo, hi),
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("assertions required")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--collider", type=Path)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = run(args.collider)
    if args.verify:
        assert result == json.loads(OUT.read_bytes())
        print(
            "Verified two-count surveys, charge reports, path completion and blocker controls."
        )
    else:
        print(json.dumps(result, indent=2))
