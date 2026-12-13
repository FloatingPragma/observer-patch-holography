"""One strict split, the upper's idle booking, and two quiet Level 202 controls."""

import argparse
import json
from pathlib import Path

import sympy as sp

from ...catalogue_balance import listeners as l
from ...coherent_reference import measure as native
from ...light_balance.support.phase import incidence

OUT = Path(__file__).with_name("readings.json")
A, H, B = 1553777120, 1553776928, 1553776931
CENTRES = [48718073, 48693769, 48693805]
SPUR = (1553777121, 1553777132)


def archive(collider):
    get = l.native(l.ARCHIVE, collider.resolve() / "docs/LSS")
    index = {}

    def address(i):
        key = get(i)[0]
        assert index.setdefault(key, i) == i
        return key

    def across(i, s):
        _, peers, _, back, row, e = get(i)
        j, t = peers[s], back[s]
        _, others, _, rev, other, f = get(j)
        assert others[t] == i and rev[t] == s
        assert (row[7] >> s) & (other[7] >> t) & 1
        u, v = row[s + 4], other[t + 4]
        assert u >> 4 == v >> 4 in (0, 1)
        assert (u & 3, u >> 2 & 3) == (v >> 2 & 3, v & 3)
        assert e[s] == -f[t] == e[6] - e[5] if u >> 4 else e[s] == f[t] == 0
        return j, t

    def loop(i, s):
        start, face = (i, s), []
        for _ in range(6):
            face.append(address(i))
            i, t = across(i, s)
            s = (t + 1) % 3
        assert (i, s) == start and len(set(face)) == 6
        return face

    stars = {}
    for i in CENTRES:
        stars[str(address(i))] = [address(across(i, s)[0]) for s in range(3)]
    assert get(index[A])[4][3:5] == (0, 18)
    assert get(index[H])[4][3] == 2 and get(index[H])[4][6] == 24
    faces = [loop(index[H], s) for s in (0, 2)]
    assert address(across(index[SPUR[0]], 0)[0]) == SPUR[1]
    i = index[H]
    row, e = get(i)[4:]
    assert row[22:24] == (1, 1)
    j, t = across(i, row[23])
    assert address(j) == B
    f = get(j)[5]
    assert (e[7], f[7]) == (1, t)
    assert (e[3], e[4], f[3], f[4]) == (1, 0, -1, 0)
    booking = [H, 1, e[3], e[4], B, t, f[3], f[4]]
    rows = {}
    for key, i in sorted(index.items()):
        row, e = get(i)[4:]
        assert sum(x for x in e[:3] if x != -128) == e[6] - e[5]
        assert row[1] in (0, 1, 2)
        rows[str(key)] = [i, *row[:2], *e[5:7], *e[:3]]
    return dict(stars=stars, faces=faces, rows=rows, booking=booking)


def measure(source):
    rows = {int(k): v for k, v in source["rows"].items()}
    stars = {int(k): v for k, v in source["stars"].items()}
    assert rows[A][1:5] == [2, 1, -3, -3] and rows[H][1:5] == [0, 1, 0, 0]
    assert source["booking"] == [H, 1, 1, 0, B, 2, -1, 0]
    # All nonzero sharp terms of either strict orientation leave a neutral peer.
    strict = [
        r for r in native.columns() if r[0] == "repair" and {r[1], r[2]} == {0, 6}
    ]
    assert len(strict) == 8 and all({r[3], r[4]} == {4, 5} for r in strict)
    assert any(r[1:6] == [6, 0, 5, 4, 0] for r in strict)
    assert rows[1553752816][1:5] == [1, 1, -3, -3]
    assert rows[1553752852][1:5] == [2, 2, -3, -3]
    assert rows[B][1:5] == [1, 1, 1, 1]
    assert native.swap_term(4, 1).flux == 1 and native.swap_term(1, 4, 1).flux == 0
    for i, peers in stars.items():
        assert rows[i][4] == -3
        assert [rows[x][4] for x in peers] == ([0, 1, 1] if i == A else [1, 1, 1])

    faces = source["faces"]
    links, c = incidence(faces)
    links.append(SPUR)
    c = c.col_join(sp.zeros(1, 2))
    sites = sorted(set(sum(faces, [])) | set(SPUR))
    d = sp.Matrix([[int(i == x) - int(i == y) for x, y in links] for i in sites])
    assert d.rank() == 10 and c.rank() == 2 and not any(d * c)
    lift = d.T * (d * d.T + sp.ones(len(sites))).inv()
    q = sp.Matrix([rows[x][4] for x in sites])
    before = lift * q
    kick = sp.zeros(len(links), 1)
    kick[links.index((H, B))] = source["booking"][2]
    assert d * before == q
    after = lift * (q + d * kick)
    blank = lift * sp.Matrix(
        [0 if i in [A, *stars[A], B] else rows[i][4] for i in sites]
    )
    g = after - blank
    assert g == -d[sites.index(A), :].T and g.dot(blank) == 0
    r = before + kick - after
    assert not any(d * r) and not any(c.T * after)
    turns = c.T * kick
    assert turns.dot((c.T * c).inv() * turns) == r.dot(r)

    def price(v):
        return str(v.dot(v) / 36)

    return dict(
        release=l.RELEASE,
        run=l.RUN,
        manifest_sha256=l.MANIFEST,
        directory_sha256=l.INDEX,
        block=l.BLOCK,
        archive=source,
        scope="Archived sharp charges and changes. Calculated stationary fields on a closed copy.",
        links=[
            [a, b, str(x), str(y), str(z)]
            for (a, b), x, y, z in zip(links, blank, before, after)
        ],
        before=price(before),
        after=price(after),
        blank=price(blank),
        isolated_before=price(before - blank),
        isolated_after=price(g),
        first_magnetic=list(map(str, -turns / 3)),
        circulating=price(r),
        immediate_excess=str(
            ((before + kick).dot(before + kick) - blank.dot(blank)) / 36
        ),
        stationary_excess=str((after.dot(after) - blank.dot(blank)) / 36),
        single_rest_cost=None,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("collider", type=Path)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("Use assertions")
    text = json.dumps(measure(archive(args.collider)), indent=2) + "\n"
    if args.verify:
        assert OUT.read_text() == text
    else:
        OUT.write_text(text)
