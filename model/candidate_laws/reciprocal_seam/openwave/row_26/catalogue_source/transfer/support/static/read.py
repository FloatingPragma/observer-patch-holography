"""A reversible static field battery made of the same two screened lowers."""

from argparse import ArgumentParser
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
import sympy as s

from .. import read as source
from ..leak import read as leak

OUT = Path(__file__).with_name("readings.json")
MAIN = (916, 924)
UPPERS = (664, 968)
WORD = ((919, 917), (948, 936), (1048, 1051), (913, 1042), (918, 1049), (927, 926))


def chart(collider=None):
    links, d, c, _, _, _, _, _ = leak.data(collider)
    owners = sorted(set(sum(links, ())))
    g = json.loads(leak.halo.PARENT.read_bytes())
    h = json.loads(leak.halo.HALO.read_bytes())
    edges, _, full, _, _ = source.esc.topology(
        {k: g[k] + h[k] for k in ("faces", "missing")}
    )
    face = full[[edges.index(e) for e in links], :]
    assert face[:, :61] == c
    stars = {
        x for x, row in zip(owners, (d * face).tolist(), strict=True) if not any(row)
    }
    assert len(stars) == 185
    return links, owners, d, face, stars


def candidates(links, stars):
    nb = {i: {sum(e) - i for e in links if i in e} for i in stars}
    centres = sorted(i for i in stars if len(nb[i]) == 3 and nb[i] <= stars)
    seen = 0
    choices = {}
    for i, j in combinations(centres, 2):
        support = {i, j} | nb[i] | nb[j]
        if len(support) != 8:
            continue
        seen += 1
        cross = sorted((a, b) for a in support for b in nb[a] - support)
        if len(cross) == len({a for a, b in cross}) == len({b for a, b in cross}):
            choices[i, j] = tuple(cross)
    assert len(centres) == 105 and seen == 5155 and len(choices) == 5
    assert [k for k, v in choices.items() if len(v) == 6] == [MAIN]
    assert choices[MAIN] == tuple(sorted(WORD))
    choices[MAIN] = WORD
    return choices


def verify(geometry, pair, swaps):
    links, owners, d, face, stars = geometry

    def potential(sites):
        return s.Matrix([-int(i in sites) for i in owners])

    p = potential(pair)
    first = d.T * p
    charge = d * first
    donors = [i for i, q in zip(owners, charge, strict=True) if q == 1]
    sites = set(donors) | set(pair)
    assert sites <= stars and len(donors) == 6
    start = {
        i: 5 if i in pair else 1 if i in donors else 4 if i in UPPERS else 0
        for i in owners
    }
    assert charge == s.Matrix([source.Q[x] for x in start.values()])
    step = potential(sites)
    jump = d.T * step
    assert set(i for i, x in enumerate(jump) if x) == {
        links.index(tuple(sorted(e))) for e in swaps
    }
    assert all((start[i], start[j]) == (1, 0) for i, j in swaps)
    word = tuple(links.index(tuple(sorted(e))) for e in swaps)
    actual, after, tags = source.stroke(start, links, word)
    back, returned, rev = source.stroke(after, links, word[::-1])
    assert actual == jump and back == -jump and returned == start
    assert all(tags[rev[i]] == i for i in owners)
    last = first + jump
    assert d * last == s.Matrix([source.Q[after[i]] for i in owners])
    assert all(not any(face.T * x) for x in (first, jump, last))
    assert charge.dot(step) == first.dot(jump) == 0
    assert (
        first.dot(first) == 6
        and jump.dot(jump) == len(word)
        and last.dot(last) == 6 + len(word)
    )
    # Deleting one exchange prevents the field from remaining stationary.
    held = word[-1]
    bad = source.stroke(start, links, word[:-1])[0]
    correction = -face.T * bad / 3
    assert any(correction)
    # The electric response at the omitted edge follows after one free count.
    areas = [
        len(g)
        for path in (leak.halo.PARENT, leak.halo.HALO)
        for g in json.loads(path.read_bytes())["faces"]
    ]
    failed = sum(face[held, i] * y / (3 * areas[i]) for i, y in enumerate(correction))
    assert failed
    return dict(
        centres=list(pair),
        donors=donors,
        swaps=[list(e) for e in swaps],
        low=str(first.dot(first) / 36),
        high=str(last.dot(last) / 36),
        work=str(jump.dot(jump) / 36),
        missing=list(swaps[-1]),
        one_count_sorted_missing=str(failed),
    )


def setup(geometry):
    links, owners, d, _, _ = geometry
    original = source.r.fixture()[1]
    start = {i: original.get(i, 0) for i in owners}
    dest = {
        i: 5 if i in MAIN else 1 if i in dict(WORD) else 4 if i in UPPERS else 0
        for i in owners
    }
    q = start.copy()
    word = ()
    transpositions = []
    for i in owners:
        if q[i] != dest[i]:
            j = next(j for j in owners if j > i and q[j] == dest[i] and q[j] != dest[j])
            path = source.path(i, j, links, range(len(links)))
            word += path + path[-2::-1]
            q[i], q[j] = q[j], q[i]
            transpositions.append([i, j])
    impulse, actual, _ = source.stroke(start, links, word)
    assert actual == dest
    assert d * impulse == s.Matrix(
        [source.Q[dest[i]] - source.Q[start[i]] for i in owners]
    )
    return dict(exchanges=len(word), transpositions=transpositions)


def core(geometry):
    import numpy as np

    _, owners, d, _, stars = geometry
    core = sorted(source.r.fixture()[1])
    active = [owners.index(i) for i in core]
    lap = d * d.T
    cols = [i for i, j in enumerate(owners) if j in stars]
    outer = lap[[i for i in range(len(owners)) if i not in active], cols]
    zeros = [i for i in range(outer.cols) if not any(outer[:, i])]
    # A nonzero minor mod a prime lower bounds the real rank. The zero
    # columns provide the matching upper bound.
    a = np.array(outer, dtype=np.int64)
    p = 1000003
    rank = 0
    for i in range(a.shape[1]):
        valid = np.flatnonzero(a[rank:, i] % p)
        if len(valid):
            j = rank + valid[0]
            a[[j, rank]] = a[[rank, j]]
            a[rank] = a[rank] * pow(int(a[rank, i]), -1, p) % p
            a[rank + 1 :] = (a[rank + 1 :] - a[rank + 1 :, i, None] * a[rank]) % p
            rank += 1
    assert rank + len(zeros) == 185
    remaining = [cols[i] for i in zeros]
    P = lap[active, remaining]
    N = s.Matrix.hstack(*P.T.nullspace())
    norm = s.ilcm(*[x.q for x in N])
    b = np.array(norm * N, dtype=np.int64)
    assert np.max(np.abs(b)) < 10000
    # Possible colour and lower locations, with all remaining sites neutral.
    count = 0
    for negatives in combinations(range(13), 2):
        for positives in combinations([i for i in range(13) if i not in negatives], 6):
            assert np.any(
                sum(b[j] for j in positives) - 3 * sum(b[j] for j in negatives)
            )
            count += 1
    return dict(rank=rank, free=[owners[i] for i in remaining], excluded=count)


def run(collider=None):
    g = chart(collider)
    choices = candidates(g[0], g[-1])
    saved = json.loads(leak.OUT.read_bytes())
    assert sha256(leak.halo.PARENT.read_bytes()).hexdigest() == saved["geometry"]
    assert sha256(leak.halo.HALO.read_bytes()).hexdigest() == saved["halo"]
    return dict(
        **{
            k: saved[k]
            for k in (
                "run",
                "release",
                "blocks",
                "lead",
                "geometry",
                "halo",
                "manifest_sha256",
                "index_sha256",
            )
        },
        core=core(g),
        setup=setup(g),
        upper=list(UPPERS),
        main=list(MAIN),
        pairs_checked=5155,
        choices=[verify(g, k, v) for k, v in choices.items()],
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("assertions required")
    p = ArgumentParser(description=__doc__)
    p.add_argument("--verify", action="store_true")
    p.add_argument("--collider", type=Path)
    args = p.parse_args()
    result = run(args.collider)
    if args.verify:
        assert result == json.loads(OUT.read_bytes())
        print("Verified two charged stars and their stationary work.")
    else:
        print(json.dumps(result, indent=2))
