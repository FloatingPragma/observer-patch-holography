"""Five exchange bills on the charged lead, then enlarge the aperture by one hexagon."""

import argparse
from itertools import combinations
import json
from pathlib import Path
import subprocess

import sympy as sp

from ..measure import A, B, l

HERE = Path(__file__).resolve().parent
OUT = HERE / "receipts.json"
H, X, Y, Z = 1553752688, 1553752996, 1553752666, 1553752691
PLANS = [
    [[A, H], [B, Y], [A, B]],
    [[A, B], [H, Z], [A, H]],
    [[A, B], [A, X]],
    [[B, Y]],
    [[H, Z]],
]
LIGHT = "3805cc174606dc5144b14af892abb97de165efe65ad7fb6ee3d2b8aa05956b92"


def walk(face):
    return zip(face, face[1:] + face[:1], strict=True)


def archive(collider):
    get = l.native(l.ARCHIVE, collider.resolve() / "docs/LSS")
    l.geometry(get)
    original = json.loads(l.checked((HERE.parent / "light.json").read_bytes(), LIGHT))
    faces = original["aperture"]["faces"]
    index = {A: l.A}

    def cycle(i, s):
        start = i, s
        loop, missing = [], []
        for _ in range(6):
            x, peers, _, back, row, e = get(i)
            j, t = peers[s], back[s]
            y, others, _, rev, partner, f = get(j)
            assert (others[t], rev[t]) == (i, s)
            assert index.setdefault(y, j) == j
            enrolled = row[7] >> s & partner[7] >> t & 1
            assert row[4 + s] >> 4 == partner[4 + t] >> 4
            if enrolled:
                assert row[4 + s] >> 4 in (0, 1) and e[s] == -f[t]
            else:
                assert row[4 + s] >> 4 == 3
                missing.append([x, y])
            loop.append(x)
            i, s = j, (t + 1) % 3
        assert (i, s) == start and len(set(loop)) == 6
        return loop, missing

    assert [cycle(l.A, k) for k in range(3)] == [(f, []) for f in faces]
    sites = sorted(index)
    assert {str(x): get(index[x])[5][6] for x in sites} == original["aperture"][
        "charges"
    ]
    inside = {edge for f in faces for edge in walk(f)}
    outside = {}
    for x, y in sorted(inside):
        if (y, x) in inside:
            continue
        i = index[y]
        loop, missing = cycle(i, get(i)[1].index(index[x]))
        outside.setdefault(frozenset(loop), dict(face=loop, abstentions=missing))
    assert (
        len(outside) == 9 and sum(not x["abstentions"] for x in outside.values()) == 4
    )
    homes = {str(x): [get(i)[4][1], get(i)[5][6]] for x, i in sorted(index.items())}

    def contact(x, y):
        _, peers, ports, _, _, _ = get(index[x])
        slot = peers.index(index[y])
        return [x, slot, ports[slot]]

    contacts = [[contact(x, y), contact(y, x)] for *_, (x, y) in PLANS]
    return dict(
        faces=faces,
        neighbours=list(outside.values()),
        load_and_thirds=homes,
        contacts=contacts,
    )


def chart(faces, charges):
    sites = sorted(set(sum(faces, [])))
    edges = sorted({tuple(sorted(e)) for f in faces for e in walk(f)})
    d = sp.Matrix([[int(x == i) - int(x == j) for i, j in edges] for x in sites])
    lift = d.T * (d * d.T + sp.ones(len(sites))).inv()

    def gradient(source):
        q = sp.Matrix([source.get(x, 0) for x in sites])
        e = lift * q
        assert d * e == q
        return e

    def cost(e):
        return e.dot(e) / 36

    field = gradient(charges)
    partitions = []
    for group in combinations(sorted(x for x, q in charges.items() if q == 1), 3):
        part = gradient({A: -3, **dict.fromkeys(group, 1)})
        blank = field - part
        cross = part.dot(blank) / 18
        assert cost(field) == cost(part) + cost(blank) + cross
        partitions.append((group, cross, cost(part), all(x.is_integer for x in part)))
        if group == tuple(sorted((X, Y, Z))):
            reference = list(map(str, blank))
            chosen = dict(
                pattern=str(cost(part)),
                blank=str(cost(blank)),
                cross=str(cross),
                excess=str(cost(field) - cost(blank)),
            )
    assert len(partitions) == 20
    return dict(
        faces=faces,
        links=[[a, b, str(v)] for (a, b), v in zip(edges, field, strict=True)],
        blank_links=reference,
        owners=len(sites),
        work=str(cost(field)),
        chosen=chosen,
        zero_cross=[list(g) for g, c, w, k in partitions if c == 0],
        integral=[list(g) for g, c, w, k in partitions if k],
        smallest_nonzero=str(min(abs(c) for g, c, w, k in partitions if c)),
    )


def run(source, collider=None, meter=None):
    faces = source["faces"]
    homes = source["load_and_thirds"]
    sites = set(sum(faces, []))
    charges = {x: homes[str(x)][1] for x in sites}
    # All colour labels have the same exchange current. Use representative 1.
    code = {(0, 0): 0, (1, 0): 4, (1, -3): 5, (1, 1): 1}
    stocks = {x: code[tuple(homes[str(x)])] for x in sites}
    assert [stocks[x] for x in (A, H, B, X, Y, Z)] == [5, 4, 0, 1, 1, 1]
    charts = [chart(faces, charges)]
    for neighbour in source["neighbours"]:
        if not neighbour["abstentions"]:
            charts.append(chart(faces + [neighbour["face"]], charges))
    if collider is not None:
        data = dict(
            A=A,
            B=B,
            H=H,
            remove=[A, X, Y, Z],
            plans=PLANS,
            stocks=stocks,
            charts=charts,
        )
        meter = json.loads(
            subprocess.check_output(
                ["node", HERE / "meter.mjs", collider],
                input=json.dumps(data),
                text=True,
            )
        )
    for c, rows, reading in zip(charts, meter["records"], meter["static"], strict=True):
        assert len(rows) == 5
        assert reading == [c["work"], c["chosen"]["blank"], c["chosen"]["excess"]]
        c["removed_by_five_bills"] = str(-sum(sp.Rational(r["bill"]) for r in rows))
    return dict(
        release=l.RELEASE,
        run=l.RUN,
        manifest_sha256=l.MANIFEST,
        index_sha256=l.INDEX,
        block=l.BLOCK,
        lead=79044661257994,
        light_sha256=LIGHT,
        scope="Static field replicas. New sites vacant. Matched field bills for lower and double.",
        source=source,
        plans=PLANS,
        supports=sorted((X, Y, Z)),
        charts=charts,
        meter=meter,
        rest_energy=None,
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("collider", type=Path)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        raise SystemExit("Use assertions")
    data = (
        json.dumps(run(archive(args.collider), collider=args.collider), indent=2) + "\n"
    )
    if args.verify:
        assert OUT.read_text() == data
    else:
        OUT.write_text(data)
