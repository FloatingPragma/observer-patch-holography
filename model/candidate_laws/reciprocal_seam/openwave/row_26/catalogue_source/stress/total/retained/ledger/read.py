"""Close the enrolled cut, test momentum moments and audit launch work."""

import argparse
from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path

from .. import read as held
from .strokes import replay

HERE = Path(__file__).resolve().parent
r = held.r
SEAM = (r.A, r.B)


def enclosure(rows, g, d, tours):
    # Use ALL enrolled neighbours of every inside owner, including bridges.
    ids = {i: k for i, k, *_ in rows}
    inside = {i for pair, x in g.items() if x for i in pair}
    assert len(inside) == 15
    assert all(set(e) <= inside for e, x in d.items() if x)
    assert all(set(arm) <= inside for arm in r.MATCHED)
    assert all(set(e) <= inside for t in tours for e in t["exchanges"])
    ports = {
        (k, ids[j])
        for _, k, peers, _, mask, _ in rows
        if k in inside
        for j, state in zip(peers, mask, strict=True)
        if state != 3
    }
    internal = {(a, b) for a, b in ports if b in inside}
    assert {(b, a) for a, b in internal} == internal
    assert {tuple(sorted(e)) for e in internal} == {e for e, x in g.items() if x}
    (bridge,) = ports - internal
    assert bridge == (1360241592, 1360241544)
    assert d[bridge[::-1]] == g[bridge[::-1]] == 0
    return dict(
        owners=sorted(inside),
        internal_contacts=len(internal) // 2,
        outward_bridge=list(bridge),
        tour_lengths=[len(t["exchanges"]) for t in tours],
    )


def reciprocal(g, d, inside):
    def potential(a):
        u = {1360241544: Q(0)}
        while True:
            n = len(u)
            for (i, j), x in a.items():
                if i in u:
                    u.setdefault(j, u[i] - x)
                if j in u:
                    u.setdefault(i, u[j] + x)
            if n == len(u):
                break
        assert all(u[i] - u[j] == x for (i, j), x in a.items())
        assert all(not v or i in inside for i, v in u.items())
        return u

    def divergence(a, i):
        return sum(x * ((i == j) - (i == k)) for (j, k), x in a.items())

    v, p = map(potential, (g, d))
    L, _, H = r.MATCHED
    (a,), (b,) = set(H) - set(L), set(L) - set(H)
    assert all(
        divergence(g, i) == (i == a) - (i == b)
        and divergence(d, i) == (i == r.A) - (i == r.B)
        for i in v
    )
    edge_work = {e: g[e] * d[e] / 12 for e in g}
    owner_work = {k: sum(t / 2 for e, t in edge_work.items() if k in e) for k in v}
    total = sum(edge_work.values())
    rows = []
    for u, f, (i, j) in ((v, d, SEAM), (p, g, (a, b))):
        # Moving the contact price to the two charges changes the profile
        # by an explicit divergence, zero across the single bridge.
        transfer = {(x, y): (u[x] + u[y]) * z / 24 for (x, y), z in f.items()}
        assert all(not z or set(e) <= set(inside) for e, z in transfer.items())
        assert all(
            u[k] * divergence(f, k) / 12 - owner_work[k] == divergence(transfer, k)
            for k in u
        )
        assert (u[i] - u[j]) / 12 == total == Q(25, 1224)
        rows.append(dict(endpoints=[i, j], credits=[str(u[i] / 12), str(-u[j] / 12)]))
    return dict(
        work=str(total), routes=rows, half_contact_at_opening_owner=str(owner_work[r.A])
    )


def control(g, d):
    # One free step. Only faces incident on the opening contribute there.
    patch = next(
        k for k in r.price.send.m.source_data()[1] if k["ids"][:2] == [77348, 77458]
    )
    cols = {
        f: [
            int(left == j) - int(right == j)
            for left, right in zip(patch["left"], patch["right"], strict=True)
        ]
        for j, f in enumerate(patch["ids"])
    }
    j = next(i for i, t in enumerate(patch["taps"]) if (t[0], t[3]) == SEAM)
    faces = [f for f, c in cols.items() if c[j]]
    assert all(patch["corners"][patch["ids"].index(f)] == 6 for f in faces)

    def first(pulse):
        return pulse[j] - sum(
            Q(cols[f][j], 9) * sum(x * y for x, y in zip(cols[f], pulse, strict=True))
            for f in faces
        )

    rows = [(Q(1, 2), [3 * int(i == j) for i in range(len(patch["taps"]))])]
    rows.extend(
        (-Q(abs(n), 408), [3 * (1 if n > 0 else -1) * x for x in cols[f]])
        for f, n in held.FACE.items()
    )
    # H minus L work entering each seam from each face on step one.
    # The full mixed term belongs to the face. For a pulse z the only
    # part of (E+E')B' that survives H minus L is 2g B'(z).
    paired = 0
    tv = Q(0)
    for idx, (face, col) in enumerate(cols.items()):

        def magnetic(z):
            return -Q(2, patch["corners"][idx]) * sum(
                x * y for x, y in zip(col, z, strict=True)
            )

        fields = [w * magnetic(z) for w, z in rows]
        assert sum(fields) == 0
        if not any(fields):
            continue
        for sign, t in zip(col, patch["taps"], strict=True):
            grad = g.get(tuple(sorted((t[0], t[3]))), 0) * (1 if t[0] < t[3] else -1)
            if not grad or not sign:
                continue
            contributions = [sign * grad * b / 54 for b in fields]
            assert sum(contributions) == 0
            paired += 1
            tv += sum(map(abs, contributions))
    assert paired > 0 and tv > 0
    out = []
    for read in (lambda z: z[j], first):
        m = sum(w * read(z) for w, z in rows)
        t = sum(w * read(z) ** 2 for w, z in rows)
        assert m == Q(3, 2) * d[SEAM]
        out.append(dict(mean=str(m), raw_second=str(t)))
    drift = 3 * g[SEAM] * (Q(out[1]["raw_second"]) - Q(out[0]["raw_second"]))
    assert drift != 0
    return dict(
        launch=out[0],
        one_count=out[1],
        cube_slope_change=str(drift),
        incident_pairs=paired,
        absolute_current_before_cancellation=str(tv),
    )


def run(full=False):
    raw = (held.HERE / "readings.json").read_bytes()
    previous = json.loads(raw)
    assert previous == held.run(full)
    g, d = held.gradients()
    db = json.loads((r.price.HERE / "sample.json").read_bytes())[1]
    cut = enclosure(db, g, d, previous["parked_tours"])
    return dict(
        release=previous["release"],
        run=previous["run"],
        manifest_sha256=previous["manifest_sha256"],
        retained_sha256=sha256(raw).hexdigest(),
        cut=cut,
        launch_work=replay(db, cut, previous["parked_tours"]),
        reciprocal=reciprocal(g, d, cut["owners"]),
        opening_control=control(g, d),
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("assertions required")
    args = argparse.ArgumentParser(description=__doc__)
    args.add_argument("--full", action="store_true")
    args.add_argument("--verify", action="store_true")
    opts = args.parse_args()
    result = run(opts.full)
    if opts.verify:
        assert result == json.loads((HERE / "readings.json").read_text())
        print(
            "Verified the enclosed contacts, reciprocal work and third-moment control."
        )
    else:
        print(json.dumps(result, indent=2))
