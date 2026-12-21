"""Read saved Duet bills, independently invert the neutral and face responses.

No producer modules, laws or simulation runs are called.
"""

import gzip
from hashlib import sha256
import json
from pathlib import Path
from sympy import Matrix, eye, ones
from fractions import Fraction as F


HERE = Path(__file__).resolve().parent
METER = HERE
PULSE = HERE.parent / "row_04/reserve_pulse.json.gz"


def layout():
    journal = json.loads(gzip.decompress(PULSE.read_bytes()))["actual"]["journal"]
    pin = sha256(
        json.dumps(journal, sort_keys=True, separators=(",", ":")).encode()
    ).hexdigest()
    assert pin == "88d6150851dd5ac7c03c6b93323383335aac41c14c2a4d8ec6af88680297d163"
    E, Fc = {}, {}
    for row in journal:
        tab = Fc if row["kind"] == "face" else E
        assert tab.setdefault(row["index"], row["homes"]) == row["homes"]
    edges = [E[k] for k in range(30)]
    faces = [Fc[k] for k in range(12)]
    assert all(x < y for x, y in edges)
    nb = [[j for j in range(20) if sorted((i, j)) in edges] for i in range(20)]
    d = []
    for h in range(20):
        got = {h: 0}
        for k in range(5):
            for i in list(got):
                for j in nb[i]:
                    got.setdefault(j, k + 1)
        d.append([got[j] for j in range(20)])
    # Reconstruct the work using only the first receipt scores times 258.
    H = Matrix([[[258, 80, 31, 13, 8, 6][v] for v in row] for row in d])
    L = sum(H[0, :]) * H.inv() - eye(20)
    G = (L + ones(20)).inv()
    # Infer the dual Laplacian from overlaps of observed pentagons.
    A = Matrix([[int(len(set(f) & set(g)) == 2) for g in faces] for f in faces])
    assert A * ones(12, 1) == 5 * ones(12, 1)
    Z = (5 * eye(12) - A + ones(12)).inv()
    return edges, faces, G, A, Z


def cost(mat, v):
    x = Matrix(v)
    return F((x.T * mat * x)[0])


def cycles(edges, faces):
    # Orient the first face by the booked 0 -> 1 crossing, then cancel
    # the sign of each common side. This fixes one global convention.
    signs = {}
    while len(signs) < 12:
        old = len(signs)
        for j, face in enumerate(faces):
            if j in signs:
                continue
            path = [min(face)]
            while len(path) < 5:
                path.append(
                    min(
                        k
                        for k in face
                        if k not in path and sorted((path[-1], k)) in edges
                    )
                )
            side = {
                edges.index(sorted((a, b))): 1 if a > b else -1
                for a, b in zip(path, path[1:] + path[:1])
            }
            orient = {
                -line[k] * v
                for line in signs.values()
                for k, v in side.items()
                if k in line
            }
            if orient or j == 0:
                assert len(orient) <= 1
                scale = next(iter(orient), 1)
                signs[j] = {k: v * scale for k, v in side.items()}
        assert len(signs) > old
    return signs


def calibration(edges, A, Z, C):
    raw = json.loads((METER / "loops.json").read_text())
    rows = []
    for run in raw["runs"]:
        path = run["path"]
        assert path[0] == path[-1] and len(set(path)) == len(path) - 1
        walk = run["approvals"][: len(path) - 1]
        # These are simple loops on initially blank contacts, one unit
        # per crossing. The terminal reserve survey does not change a seam.
        for i, (k, choice, masks, _) in enumerate(walk):
            assert edges[k] == sorted(path[i : i + 2])
            assert choice == int(path[i] > path[i + 1])
            assert bytes.fromhex(masks)[-1] == 3
        debit = len(walk)
        seam = {k: 2 * choice - 1 for k, choice, *_ in walk}
        assert run["face"] == [
            sum(v * seam.get(k, 0) for k, v in C[i].items()) for i in range(12)
        ]
        assert debit == run["debit"] == cost(Z, run["face"])
        f = Matrix(run["face"])
        assert sum(f) == 0
        rows.append([(f.T * A**j * f)[0] for j in range(3)])
    B = Matrix(rows)
    assert B.det() != 0
    weights = B.inv() * Matrix([r["debit"] for r in raw["runs"]])
    return dict(determinant=int(B.det()), weights=list(map(str, weights)))


def trial(r, rows, edges, faces, G, Z, C):
    # Terminal work reader. Each face uses one member's version clock.
    version = [0] * 20
    receipts = [0] * 20
    stops = 0
    last = {}
    approved = {}
    net = 0
    departures = []
    moves = []
    releases = 0
    for j, (kind, k, c, m, bill, *extra) in enumerate(rows):
        homes = faces[k] if kind == 1 else edges[k]
        full = m + 1 == 1 << len(homes)
        for h in homes:
            version[h] += 1
        if not full:
            assert bill == 0
        net += bill
        mark = 0
        if kind == 0 and extra:
            assert full and len(extra) in (2, 4)
            if len(extra) == 4:
                mark = 1 << stops
                stops += 1
            moves.append((j, k, c, len(extra)))
        if full:
            for h in homes:
                mark |= receipts[h]
            for h in homes:
                receipts[h] = mark
        if kind == 1:
            assert len(extra) == 1
            if bill:
                assert full and bill < 0
                releases += 1
            v = version[homes[0]]
            assert k not in last or last[k][0] < v
            last[k] = (v, extra[0], full, all(receipts[h] == 3 for h in homes))
            if full:
                approved[k] = extra[0]
    assert net % 2 == 0 and stops == 2
    f = [last[i][1] for i in range(12)]
    assert max(map(abs, f)) <= 2 and sum(f) == 0 and all(last[i][3] for i in range(12))
    corrected = F(net, 2) + 4 - cost(Z, f)
    # Compare with the prediction only after reading the total.
    index, flip = r // 6, r // 3 % 2
    x, y = [(6, 15), (5, 19), (8, 18), (14, 13)][index][:: 1 - 2 * flip]
    q = [int(i in (0, y)) - int(i in (2, x)) for i in range(20)]
    predicted = cost(G, q)
    assert corrected == predicted
    # Recompute every moving bill from signed load records and strict count.
    delta = [0] * 20
    gain = {}
    for j, k, c, n in moves:
        a, b = edges[k]
        u, v = 1 - q[a] + delta[a], 1 - q[b] + delta[b]
        g = (u + v + c) // 2 - u
        assert abs(g) == 1 and n == 2 * abs(u - v)
        gain[j] = g
        step = [g * ((i == a) - (i == b)) for i in range(20)]
        departures.append((j, step))
        delta = [d + z for d, z in zip(delta, step, strict=True)]
    assert delta == q
    seam = [0] * 30
    before_after_changed = 0
    for j, (kind, k, c, m, bill, *extra) in enumerate(rows):
        if kind == 1:
            incoming = sum(seam[e] * v for e, v in C[k].items())
            if m == 31 and abs(incoming) >= 3:
                before_after_changed += 1
                for e, v in C[k].items():
                    seam[e] -= v * (1 if incoming > 0 else -1)
                assert bill == 2 * (5 - 2 * abs(incoming))
            else:
                assert not bill
            assert extra == [sum(seam[e] * v for e, v in C[k].items())]
        elif j in gain:
            g = gain[j]
            assert bill == 2 * (1 + 2 * g * seam[k]) - 4 * (len(extra) == 4)
            seam[k] += g
        else:
            assert not bill
    assert before_after_changed == releases
    assert f == [sum(seam[e] * v for e, v in C[k].items()) for k in range(12)]
    assert sum(x * x for x in seam) == net // 2 + 4
    return dict(
        trial=r,
        bill=net // 2,
        correction=str(cost(Z, f)),
        work=str(corrected),
        approved_last=sum(item[2] for item in last.values()),
        missing_approved=12 - len(approved),
        stale_approved=sum(approved[i] != f[i] for i in approved),
        releases=releases,
    ), departures


def reorder(rows, steps, edges, faces, G):
    def sites(r):
        return faces[r[1]] if r[0] == 1 else edges[r[1]]

    q = Matrix.zeros(20, 1)
    for (j, d), (k, e) in zip(steps, steps[1:]):
        a, b = Matrix(d), Matrix(e)
        cross = 2 * (a.T * G * b)[0]
        if cross and all(
            set(sites(rows[j])).isdisjoint(sites(r)) for r in rows[j + 1 : k + 1]
        ):
            new = rows.copy()
            new.insert(k, new.pop(j))

            # Compare full tapes at every participant, including waits and bills.
            def tapes(data):
                out = [[] for _ in range(20)]
                for row in data:
                    for h in sites(row):
                        out[h].append(row)
                return out

            assert tapes(new) == tapes(rows)
            delta = cost(G, q + a) - cost(G, q)
            delta2 = cost(G, q + b + a) - cost(G, q + b)
            assert delta2 - delta == cross
            return dict(
                one_based=[j + 1, k + 1],
                edges=[sites(rows[j]), sites(rows[k])],
                bill_in_half_units=rows[j][4],
                static=[str(delta), str(delta2)],
                cross=str(cross),
            )
        q += a
    raise ValueError("No independent moves")


def run():
    raw = gzip.decompress((METER / "runs.json.gz").read_bytes())
    pin = sha256(raw).hexdigest()
    assert pin == "31350c2197bff9e9a4c75e808e212a35a0cd663248dd2074db0949da49aa7c31"
    edges, faces, G, A, Z = layout()
    C = cycles(edges, faces)
    ref = calibration(edges, A, Z, C)
    panel = json.loads(raw)
    assert len(panel) == 24
    reports = []
    for r, rows in enumerate(panel):
        evidence, steps = trial(r, rows, edges, faces, G, Z, C)
        reports.append(evidence)
        if r == 5:
            witness = reorder(rows, steps, edges, faces, G)
    sums = {
        name: sum(r[name] for r in reports)
        for name in ["approved_last", "missing_approved", "stale_approved", "releases"]
    }
    sums["trials_approvals_suffice"] = sum(
        not (r["missing_approved"] or r["stale_approved"]) for r in reports
    )
    return dict(
        pin=pin, calibration=ref, witness_trial_5=witness, counts=sums, runs=reports
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    result = run()
    receipt = Path(__file__).with_suffix(".json")
    if receipt.exists():
        assert json.loads(receipt.read_text()) == result
    print(json.dumps(result, indent=2))
