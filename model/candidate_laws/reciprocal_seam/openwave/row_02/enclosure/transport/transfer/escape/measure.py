"""Test for extra compact field work at the charged catalogue opening."""

from argparse import ArgumentParser
import json
from pathlib import Path
import subprocess

import sympy as sp

from .....light_balance.support import measure as support

native = support.l
OUT = Path(__file__).with_name("readings.json")
BASE = 1553752000
TAPS = [(971, 969), (1019, 1016), (644, 647)]
PIN = "b9ab1456fadcd6cb4de9f6eff6dd9a6458d82513b3a516452cc083dcaad3b870"


def edge(x, y):
    return min(x, y), max(x, y)


def sides(f):
    return zip(f, f[1:] + f[:1], strict=True)


def archive(collider):
    # Join native faces across every abstention.
    get = native.native(native.ARCHIVE, collider.resolve() / "docs/LSS")
    missing, index = set(), {}

    def face(start):
        pending, seen, rims, across = [start], set(), [], {}
        while pending:
            d = first = pending.pop()
            if first in seen:
                continue
            ring = []
            while True:
                assert d not in seen
                seen.add(d)
                i, s = d
                x, peers, _, reverse, row, e = get(i)
                j, t = peers[s], reverse[s]
                y, others, _, back, peer, f = get(j)
                assert (others[t], back[t]) == (i, s)
                x, y = x - BASE, y - BASE
                assert index.setdefault(x, i) == i
                guard = row[4 + s] >> 4
                assert guard == peer[4 + t] >> 4
                if (row[7] >> s) & (peer[7] >> t) & 1:
                    assert guard in (0, 1) and e[s] == -f[t]
                    across[x, y] = (j, t)
                else:
                    assert guard == 3
                    missing.add(edge(x, y))
                    pending.append((j, t))
                ring.append(x)
                d = j, (t + 1) % 3
                if d == first:
                    break
            assert len(ring) == len(set(ring)) == 6
            rims.append(ring)
        return rims, across

    faces, opposite = [], {}

    def include(d):
        rims, peers = face(d)
        assert opposite.keys().isdisjoint(peers)
        faces.append(rims)
        opposite.update(peers)

    for k in range(3):
        include((native.A, k))
    for x, y in list(opposite):
        if (y, x) not in opposite:
            include(opposite[x, y])
    for x, y in TAPS:
        if (y, x) not in opposite:
            include(opposite[x, y])
    for v in set(sum([r[0] for r in faces[:3]], [])):
        _, _, _, _, row, _ = get(index[v])
        assert sum(x == v for x, _ in opposite) == sum(
            r >> 4 in (0, 1) for r in row[4:7]
        )
    return dict(faces=faces, missing=sorted(map(list, missing)))


def topology(geometry):
    faces = geometry["faces"]
    absent = set(map(tuple, geometry["missing"]))
    dirs = {}
    for i, group in enumerate(faces):
        for ring in group:
            for x, y in sides(ring):
                assert (x, y) not in dirs
                dirs[x, y] = i
    assert all(dirs[x, y] == dirs[y, x] for x, y in absent)
    links = sorted({edge(x, y) for x, y in dirs} - absent)
    c = sp.Matrix(
        [
            [
                int(dirs.get(e) == i) - int(dirs.get(e[::-1]) == i)
                for i in range(len(faces))
            ]
            for e in links
        ]
    )
    d = sp.Matrix(
        [
            [int(x == a) - int(x == b) for a, b in links]
            for x in sorted(set(sum(links, ())))
        ]
    )
    assert (d * c).is_zero_matrix
    area = sp.diag(*map(len, faces))
    core = c[:, :3]
    taps = sp.Matrix(
        [[int((x, y) == e) - int((y, x) == e) for e in links] for x, y in TAPS]
    )
    inside = [i for i in range(c.rows) if any(core[i, :])]
    assert len(inside) == 15 and len(inside) - d[:, inside].rank() == core.rank() == 3
    for i in inside + [links.index(edge(*e)) for e in TAPS]:
        assert sum(abs(x) for x in c[i, :]) == 2
    assert (core.T * core) == 7 * sp.eye(3) - sp.ones(3)
    assert not any(taps[:, inside])
    return links, d, c, area, taps


def outputs(c, area, taps, e, b):
    values = []
    for _ in range(2):
        b = b - area.inv() * c.T * e / 3
        e = e + c * b / 3
        values.append(taps * e)
    return sp.Matrix.vstack(*values)


def strings(a):
    return [list(map(str, row)) for row in a.tolist()]


def mixed_control(c, area, taps):
    # Same random exterior sign in each preparation. The second correlates
    # the sign with an extra compact magnetic displacement, at fixed flux.
    outside = sp.zeros(c.cols, 1)
    assert list(area.diagonal()[8:11]) == [2, 5, 2]
    outside[8], outside[9], outside[10] = 1, -sp.Rational(1, 2), sp.Rational(1, 4)
    extra = sp.zeros(c.cols, 1)
    extra[1], extra[2] = 1, -1

    def read(b):
        assert sum(area * b) == 0
        return outputs(c, area, taps, sp.zeros(c.rows, 1), b)

    y, z = read(outside), read(outside + extra)
    assert y == -z and y.norm() != 0 and y * y.T == z * z.T
    return dict(
        outside=list(map(str, outside)),
        extra=list(map(str, extra)),
        positive_branch=[list(map(str, t)) for t in [y, z]],
        cost=str((extra.T * area * extra)[0] / 36),
    )


def recovery(links, d, c, area, taps):
    # The unknown inner readings at each of counts 1,2 are a gradient g plus
    # three circulations. Only known outward sums and exterior readings enter g.
    core = c[:, :3]
    inside = [i for i in range(c.rows) if any(core[i, :])]
    owners = [i for i in range(d.rows) if any(d[i, inside])]
    D = d[owners, inside]
    lift = D.T * (D * D.T + sp.ones(len(owners))).inv()
    L = taps * c * area.inv() * c.T
    assert L * core == -sp.eye(3)
    want = [
        i
        for i in range(c.rows)
        if i not in inside and (any(d[owners, i]) or any(L[:, i]))
    ]
    assert len(want) == 22

    def inner(before, outer, middle, after, charges):
        # Only outer is a complete set of 22 exterior samples. The three
        # arguments before, middle and after are the tap readings alone.
        p = sp.zeros(c.rows, outer.cols)
        for k, i in enumerate(want):
            p[i, :] = outer[k, :]
        grad = lift * (charges - d[owners, :] * p)
        for k, i in enumerate(inside):
            p[i, :] = grad[k, :]
        x = 9 * (after - 2 * middle + before) + L * p
        return (p + core * x)[inside, :]

    def magnetic(first, second, ref):
        def drift(x, y):
            k = inside.index(links.index(edge(x, y)))
            return 3 * (1 if x < y else -1) * (second[k, :] - first[k, :])

        a = ref + drift(968, 644)
        return sp.Matrix.vstack(a, a - drift(664, 996), a - drift(688, 664))

    assert tuple(c[links.index((644, 968)), [0, 5]]) == (-1, 1)
    return want, inside, owners, inner, magnetic


def run(geometry, collider=None):
    s = json.loads(native.checked((support.HERE / "receipts.json").read_bytes(), PIN))
    assert s["manifest_sha256"] == native.MANIFEST
    core_faces = [[x - BASE for x in f] for f in s["source"]["faces"]]
    assert geometry["faces"][:3] == [[f] for f in core_faces]
    links, d, c, area, taps = topology(geometry)
    core = c[:, :3]
    U = sp.diag(core, sp.eye(c.cols)[:, :3])
    response = outputs(c, area, taps, U[: c.rows, :], U[c.rows :, :])
    assert response[:3, :3] == sp.eye(3) / 9 and response[:3, 3:].is_zero_matrix
    assert response[3:, 3:] == sp.eye(3) / 27 and response.det() == sp.Rational(
        1, 3**15
    )
    optics = sp.diag(sp.eye(c.rows), area)
    optics[: c.rows, c.rows :] = -c / 6
    optics[c.rows :, : c.rows] = -c.T / 6
    price = U.T * optics * U / 36
    judge = response.inv().T * price * response.inv()
    assert response.T * judge * response == price
    loop = response[:, 0]
    magnetic = response[:, 3] - response[:, 4]
    want, _, _, _, _ = recovery(links, d, c, area, taps)
    closed = outputs(core, sp.eye(3), taps, U[: c.rows, :], U[c.rows : c.rows + 3, :])
    assert closed.is_zero_matrix
    # A change of the calibrated charge is outside the transverse test.
    stock = {0: 4, -3: 5, 1: 1}
    homes = s["source"]["load_and_thirds"]
    labels = {
        v: stock[homes[str(BASE + v)][1]] if homes[str(BASE + v)][0] else 0
        for v in sorted(set(sum(core_faces, [])))
    }
    for v in labels:
        load, q = homes[str(BASE + v)]
        assert int(labels[v] != 0) == load
    moves = list(sides([644, 688, 664, 996, 1016, 968]))
    moves += moves[-2:0:-1]
    if collider:
        data = dict(
            geometry=geometry, links=links, taps=TAPS, labels=labels, moves=moves
        )
        native_result = json.loads(
            subprocess.check_output(
                ["node", OUT.with_name("check.mjs"), collider],
                input=json.dumps(data).encode(),
            )
        )
        assert native_result == strings(response.T)
    return dict(
        release=s["release"],
        run=s["run"],
        manifest_sha256=s["manifest_sha256"],
        index_sha256=s["index_sha256"],
        block=s["block"],
        lead=s["lead"],
        base=BASE,
        geometry=geometry,
        taps=list(map(list, TAPS)),
        links=len(links),
        labels={str(k): v for k, v in labels.items()},
        booked_loop=list(map(list, moves)),
        response=strings(response),
        determinant=str(response.det()),
        work_from_records=strings(judge),
        error_multiplier=str(sum(abs(k) for k in judge)),
        cross_control=mixed_control(c, area, taps),
        exterior_links=[list(links[i]) for i in want],
        reference_face=5,
        random_loop=dict(
            means=[0] * 6,
            variance=list(map(str, loop.applyfunc(lambda t: t**2))),
            cost=str((loop.T * judge * loop)[0]),
        ),
        magnetic_control=list(map(str, magnetic)),
    )


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("collider", type=Path, nargs="?")
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("Enable assertions")
    geometry = (
        archive(args.collider)
        if args.collider
        else json.loads(OUT.read_bytes())["geometry"]
    )
    ans = run(geometry, args.collider)
    if args.write:
        assert args.collider
        OUT.write_text(json.dumps(ans, indent=2) + "\n")
    assert json.loads(OUT.read_bytes()) == ans
    print("Verified the Level 202 exterior contacts and both waiting times.")
