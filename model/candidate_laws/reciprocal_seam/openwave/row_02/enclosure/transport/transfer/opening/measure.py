"""Can a finite sharp programme cancel every field mode on the adjacent faces?"""

import argparse
import json
from math import lcm
from pathlib import Path

import sympy as sp

from .. import measure as transfer

t = transfer.t
OUT = Path(__file__).with_name("readings.json")


def archive(collider):
    t.archive(collider)
    get = t.native.native(t.native.ARCHIVE, collider.resolve() / "docs/LSS")

    def circuit(i, j):
        start = i, j
        face = []
        for _ in range(6):
            x, peers, _, rev, r, e = get(i)
            y, other, _, back, u, f = get(j)
            slot = peers.index(j)
            s = rev[slot]
            assert other[s] == i and back[s] == slot
            active = (r[7] >> slot) & (u[7] >> s) & 1
            assert r[4 + slot] >> 4 == u[4 + s] >> 4
            if active:
                assert r[4 + slot] >> 4 in (0, 1) and e[slot] == -f[s]
            else:
                assert r[4 + slot] >> 4 == 3 and e[slot] == f[s] == -128
            face.append((x, i, bool(active)))
            i, j = j, other[(s + 1) % 3]
        assert (i, j) == start
        return face

    rims = []
    for k in range(6):
        first = circuit(t.INDICES[k], t.INDICES[(k + 1) % 6])
        missing = [i for i, (_, _, ok) in enumerate(first) if not ok]
        if missing:
            # Follow the opposite hexagon at the single missing seam.
            assert k == 3 and missing == [2]
            second = circuit(first[3][1], first[2][1])
            assert [ok for _, _, ok in second] == [False] + [True] * 5
            assert [first[i][0] for i in (2, 3)] == [1553777042, 1553777054]
            first = first[:2] + second[1:] + first[3:]
        rims.append([x for x, _, _ in reversed(first)])
    assert list(map(len, rims)) == [6, 6, 6, 10, 6, 6]
    return dict(
        rims=rims, excluded=[1553777042, 1553777054], corners=[6, 6, 6, 12, 6, 6]
    )


def chart(source, mask):
    indices = [k for k in range(6) if mask >> k & 1]
    loops = [t.SITES[:6]] + [source["rims"][i] for i in indices]
    rims = [list(zip(f, f[1:] + f[:1], strict=True)) for f in loops]
    edges = [(t.SITES[i], t.SITES[j]) for i, j in t.EDGES] + sum(rims, [])
    links = sorted({tuple(sorted(edge)) for edge in edges})
    c = sp.Matrix([[int(e in f) - int(e[::-1] in f) for f in rims] for e in links])
    areas = sp.diag(1, *(sp.Rational(source["corners"][i], 6) for i in indices))
    assert len(links) - len({x for e in links for x in e}) + 1 == c.cols == c.rank()
    assert all(c[:, 0].dot(c[:, j]) == -1 for j in range(1, c.cols))
    return links, c, areas


def kick(links, i, j):
    return sp.Matrix([3 * (int(e == (i, j)) - int(e == (j, i))) for e in links])


def run(source):
    cases = []
    controls = []
    a, b, z = t.SITES[:3]
    for mask in range(64):
        links, c, areas = chart(source, mask)
        gram = c.T * c
        w = kick(links, a, b) + kick(links, b, z)
        coefficients = gram.inv() * c.T * w
        stationary = w - c * coefficients
        assert not any(c.T * stationary)
        denominator = lcm(*(int(x.q) for x in stationary))
        remaining = denominator
        for p in sp.factorint(3 * int(areas.det())):
            while remaining % p == 0:
                remaining //= p
        assert (remaining == 1) == (mask == 0)
        cases.append([mask, denominator, remaining])

        if mask > 1:
            continue
        # Work with changes from the stationary start. Its curl is zero.
        field = sp.zeros(len(links), 1)
        magnetic = sp.zeros(c.cols, 1)
        stocks = {x: 0 for e in links for x in e}
        stocks[a] = 5
        for j in (0, 2, 4):
            stocks[t.SITES[6 + j]] = 1
        for op in transfer.PROGRAMS["return"]:
            if op < 0:
                magnetic -= areas.inv() * c.T * field / 3
                field += c * magnetic / 3
            else:
                i, j = (t.SITES[k] for k in t.EDGES[op])
                term = t.swap_term(stocks[i], stocks[j])
                stocks[i], stocks[j] = term.left, term.right
                field += kick(links, i, j) * sp.Rational(term.flux, 3)
        assert stocks[z] == 5 and stocks[a] == 0
        r = field - stationary
        turns = c.T * field
        q = (r.dot(r) + magnetic.dot(areas * magnetic) - magnetic.dot(turns) / 3) / 36
        controls.append(
            dict(
                mask=mask,
                coefficients=list(map(str, coefficients)),
                turns=list(map(str, turns)),
                release_B=list(map(str, magnetic)),
                one_wait_B=list(map(str, magnetic - areas.inv() * turns / 3)),
                residual_cost=str(q),
            )
        )
    return dict(
        release=t.native.RELEASE,
        run=t.native.RUN,
        manifest_sha256=t.native.MANIFEST,
        directory_sha256=t.native.INDEX,
        block=t.native.BLOCK,
        source=source,
        transfer=[a, z],
        controls=controls,
        denominators=cases,
        scope="Stationary endpoints, integer writes and exact area-weighted waits. Controlled copies.",
        rest_cost=None,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("collider", type=Path)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("Use assertions")
    text = json.dumps(run(archive(args.collider)), indent=2) + "\n"
    if args.verify:
        assert text == OUT.read_text()
    else:
        OUT.write_text(text)
