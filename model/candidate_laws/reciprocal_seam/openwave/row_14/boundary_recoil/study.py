"""Exact directed work and the incidence currents of eight releases."""

from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path
import sys
import numpy as np
from ....electric import swap_term
from ..independent_offset.study import chart, src, rnd

HERE = Path(__file__).resolve().parent
H = F(1, 3)
N = 6
STRIP = [23, 24, 25, 16]
CUTS = [(48, 51), (53, 55), (73, 75)]


def strip(C, idx, E, B):
    e = E[idx] * C[idx, STRIP[:-1]]
    b = B[STRIP]
    curl = C[:, STRIP].T @ E
    a = curl.copy()
    a[:-1] -= e
    a[1:] += e
    centre = b - H * curl / 2
    return (
        e @ (centre[:-1] + centre[1:]) / 18,
        e @ (a[:-1] + a[1:]) / 18,
        (b[0] ** 2 - b[-1] ** 2) / 18,
    )


def budget(C, A, E, B):
    return E * (E - H * (C @ B)) / 18, A * B**2 / 18


def trial(t, D, m, C, A, layout, label, key, records, e):
    (u, v, x, y), pairs = layout
    region = {u, v, x, *sum(pairs, ())}
    q, J = records[key]
    assert q[y] == (-3 if key[1] == "U" else 0) and sum(q[list(region)]) == -q[y]
    idx = [t.seams.index(pair) for pair in CUTS]
    assert C[idx][:, STRIP].tolist() == [[1, -1, 0, 0], [0, -1, 1, 0], [0, 0, -1, 1]]
    assert all(a == 1 for a in A[STRIP])
    we = np.array([F((i in region) + (j in region), 2) for i, j in t.seams])
    wf = (abs(C).T @ we) / abs(C).sum(axis=0).astype(object)

    def gradient(q):
        return np.array([F(int(v), m.den) for v in D.T @ m.exact @ q])

    base = gradient(records["LL"][0])
    assert (m.den * base == e).all()
    internal = gradient(records[key[0] + "L"][0]) - base
    partner = gradient(records["L" + key[1]][0]) - base
    g = base + internal + partner
    assert (g == gradient(q)).all() and not (C.T @ g).any()
    E = base + J.astype(object)
    B = np.array([F(0)] * len(A))
    P, S, Fend, region_work, flow, parts = [], [], [], [], [], []
    edges, faces = np.nonzero(C)
    edgeG, faceG = budget(C, A, E, B)
    full = sum(edgeG) + sum(faceG)
    kick = None
    for n in range(N + 1):
        assert (D @ E == q).all()
        p, s, f = strip(C, idx, E, B)
        P.append(p)
        S.append(s)
        Fend.append(f)
        centre = B - H * (C.T @ E) / A / 2
        flux = (centre[STRIP[:-1]] + centre[STRIP[1:]]) * C[idx, STRIP[:-1]] / 18
        parts.append([r[idx] @ flux for r in (E - g, base, internal, partner)])
        assert sum(parts[-1]) == p
        region_work.append(we @ edgeG + wf @ faceG)
        if n:
            assert p - P[-2] == H * (f - (s + S[-2]) / 2)
            assert region_work[-1] - region_work[-2] == H * flow[-1]
        if n == 3 and label == "A":
            j = idx[1]
            before = 4 if key[0] == "L" else 5
            d = swap_term(before, 1).flux
            assert d == q[55] - q[53]
            after = E.copy()
            after[j] += d
            new = strip(C, idx, after, B)[0]
            ab = C[:, [24, 25]].T @ E
            side = ab.sum() - E[idx[0]] * (-1) - E[idx[2]] * (-1)
            assert new - p == -d * (B[24] + B[25] - H * side / 2) / 18
            deb = (2 * d * E[j] + d * d - H * d * (C[j] @ B)) / 18
            assert sum(map(sum, budget(C, A, after, B))) - full == deb
            kick = dict(write=d, after=rnd(new), work=rnd(deb), gain=rnd((new - p) / d))
        if n == N:
            break
        b = B - H * (C.T @ E) / A
        z = E + H * (C @ b)
        transfer = C[edges, faces] * E[edges] * (B + b)[faces] / 18
        dG = np.zeros(len(E), object)
        dW = np.zeros(len(B), object)
        np.add.at(dG, edges, transfer)
        np.add.at(dW, faces, -transfer)
        flow.append((we[edges] - wf[faces]) @ transfer)
        edgeG, faceG = budget(C, A, z, b)
        assert sum(edgeG) + sum(faceG) == full
        a, r = budget(C, A, E, B)
        assert (edgeG - a == H * dG).all() and (faceG - r == H * dW).all()
        E, B = z, b

    def vec(vals):
        return list(map(rnd, vals))

    return dict(
        which=label + key,
        total=rnd(full),
        inside=vec(region_work),
        inward=vec(flow),
        current=vec(P),
        side=vec(S),
        ends=vec(Fend),
        change=vec([b - a for a, b in zip(parts[0], parts[-1], strict=True)]),
        kick=kick,
    )


def envelope(t, D, m, layout, label, letter, records):
    """Allow any monotone split, separately on each seam in each polarity."""
    (u, v, x, _), pairs = layout
    region = {u, v, x, *sum(pairs, ())}
    w = np.array([(i in region) + (j in region) for i, j in t.seams])
    sign = D[list(region)].sum(0).astype(object)
    a, b = [
        np.array(
            [F(int(t), m.den) for t in D.T @ m.exact @ records[letter + choice][0]]
        )
        for choice in "LU"
    ]
    Dg = (a * a - b * b) / 18
    inside = sum(Dg[w == 2])
    lo = hi = inside
    values = []
    for i in np.flatnonzero(w == 1):
        p = sign[i] * a[i]
        q = sign[i] * b[i]
        lo += min(0, Dg[i]) if p * q >= 0 else -q * q / 18
        hi += max(0, Dg[i]) if p * q >= 0 else p * p / 18
        values.append([rnd(p), rnd(q)])
    assert len(values) == 7 and sum(sign * a) == 0 and sum(sign * b) == 3
    assert lo > 0 and hi < F(3, 10)
    return dict(
        which=label + letter,
        core=rnd(inside),
        outward=values,
        lower=rnd(lo),
        upper=rnd(hi),
        whole=rnd(sum(Dg)),
    )


def run(mounted=False):
    t, m, D, f, archive = chart(mounted)
    raw = (HERE.parent / "relative_motion/result.json").read_bytes()
    old = json.loads(raw)
    assert (
        old["manifest_sha256"] == src.prior.loc.src.PINS[0]
        and archive == old["archive_sha256"]
    )
    C = f.c.astype(int)
    A = np.array(t.areas)
    rows = []
    ranges = []
    for label, layout in zip("AB", (src.MAIN, src.REVERSE), strict=True):
        _, records, e = src.open_source(t, D, m, layout)
        ranges.extend(envelope(t, D, m, layout, label, k, records) for k in "LU")
        for key in src.KEYS:
            r = trial(t, D, m, C, A, layout, label, key, records, e)
            assert old["preparations"][len(rows)]["which"] == r["which"]
            rows.append(r)
    return dict(
        release=old["release"],
        manifest_sha256=old["manifest_sha256"],
        archive_sha256=archive,
        prior_sha256=sha256(raw).hexdigest(),
        seed=old["seed"],
        faces=STRIP,
        cuts=list(map(list, CUTS)),
        steps=N,
        readings=rows,
        ranges=ranges,
    )


if __name__ == "__main__":
    serial = json.dumps(run("--mounted" in sys.argv), indent=2) + "\n"
    path = HERE / "result.json"
    if "--write" in sys.argv:
        path.write_text(serial)
    assert serial == path.read_text()
    print("Eight releases reproduced.")
