"""Reconstruct the two thresholds in face coordinates and test informed exits."""

import argparse
import json
from fractions import Fraction as F
from hashlib import sha256
from itertools import pairwise, product
from math import isqrt
from pathlib import Path

import networkx as nx
import sympy as sp

from ..paired_release.audit_controls import chart
from ..released_field.complete_sphere import MANIFESTS, enrollment, require

HERE = Path(__file__).resolve().parent
GROUPS = ((0, 3, 16), (4, 7, 8), (9, 6, 11))
SITES = sum(GROUPS, ())
PROBE = 37
M = 10**12


def up(x):
    require(x >= 0, "Nonnegative squared norm")
    y = isqrt((M * M * x) // 1)
    r = F(y + (y * y < M * M * x), M)
    require(r * r >= x, "Rounded outwards")
    return r


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def first_control(sector, chart_data, raw, sharp):
    """Independent free recurrence from the unshaped tree opening."""
    C, A, L, G, X, init, edges = chart_data
    row = raw[sector]
    j = edges.index(tuple(row["edge"]))
    Y = (-X * init).row_join(X)
    phi = sp.zeros(*Y.shape)
    for _ in range(row["wait"]):
        phi -= L * Y / 3
        Y += A.inv() * phi / 3
    # The electric derivative is twice the completed-square coordinate.
    probe = (sp.zeros(len(edges), 1).row_join(G) + C * (Y - A.inv() * phi / 6))[j, :]
    a, b = edges[j]
    inc = F()
    for q, p, *_ in sharp:
        d = q[b] - q[a]
        vec = sp.Matrix([1, *(q[u] for u in SITES)])
        inc += p * d * (d + 2 * F((probe * vec)[0])) / 18
    require(inc == F(row["change"]) < 0, "Unshaped release control")
    return {"edge": [a, b], "wait": row["wait"], "change": str(inc)}


def comparison(archive):
    g = enrollment(archive)
    js = json.loads((HERE / "readings.json").read_text())
    imp = json.loads((HERE / "impulses.json").read_text())
    require(
        js["level1_manifest_sha256"] == MANIFESTS["level1"]
        and js["programme_sha256"] == digest(HERE / "impulses.json")
        and js["sphere_sha256"] == digest(archive / "level1/level1-seed2026120113.npz")
        and tuple(imp["sites"]) == SITES,
        "Inputs",
    )
    edges = sorted(g.edges)
    require(
        len(g) == 80 and len(edges) == 105 and nx.is_connected(g.subgraph(SITES)),
        "Marked core",
    )
    sides, sizes = chart(archive, g)
    A = sp.diag(*(sp.Rational(v, 6) for v in sizes))
    C = sp.zeros(len(edges), len(sizes))
    for i, e in enumerate(edges):
        f, h = sides[e]
        C[i, f] += 1
        C[i, h] -= 1
    tree = nx.Graph()
    nx.add_path(tree, [0, 4, 7, 6, 9, 37])
    tree.add_edges_from([(0, 3), (0, 16), (4, 8), (9, 11)])
    R = sp.zeros(len(edges), len(SITES))
    for j, u in enumerate(SITES):
        for a, b in pairwise(nx.shortest_path(tree, u, PROBE)):
            R[edges.index(tuple(sorted((a, b)))), j] = 1 if a < b else -1
    # Independent gradient via cycle removal. Delete the final constant face.
    K = C[:, :-1]
    L = C.T * C
    D = sp.zeros(len(g), len(edges))
    for j, (a, b) in enumerate(edges):
        D[a, j], D[b, j] = 1, -1
    require(
        (D * C).is_zero_matrix and K.rank() == len(edges) - len(g) + 1, "Cycle span"
    )
    require((A - L / 36).is_positive_definite, "Completed-square magnetic term")
    face_inverse = (K.T * K).inv()
    X = (face_inverse * (K.T * R)).col_join(sp.zeros(1, 9))
    G = R - C * X
    require(C.T * G == sp.zeros(len(sizes), 9), "Static gradients")
    require(
        D * G
        == sp.Matrix(
            len(g), len(SITES), lambda u, j: int(int(u) == SITES[j]) - int(u == PROBE)
        ),
        "Facing sums",
    )
    q0 = sp.Matrix([-3, 1, 1, 0, 1, 1, -3, 1, 1])
    Y = sp.zeros(len(sizes), 10)
    Phi = sp.zeros(*Y.shape)
    for t in range(-10, 11):
        block = sp.Matrix(imp["impulses"][abs(t)]).T
        Y += ((-block * q0) if t <= 0 else sp.zeros(len(sizes), 1)).row_join(
            block if t >= 0 else sp.zeros(len(sizes), 9)
        )
        if not t:
            Y += (-X * q0).row_join(X)
        if t < 10:
            Phi -= L * Y / 3
            Y += A.inv() * Phi / 3
    B = A.inv() * Phi
    U = C * Y
    T = U.T * U + Phi.T * B - (Y.T * L * B + B.T * L * Y) / 6
    G2 = G.T * G
    g_rows = [[F(v) for v in row] for row in G.tolist()]
    limits = {(tuple(p), s, j): F(b) for p, s, j, b in js["histories"]}
    require(
        len(limits) == len(js["histories"]) == 162
        and max(limits.values()) == F(js["raw_norm_upper"]) < F(1, 20),
        "Tolerance and history count",
    )
    result = []
    for sector, target in enumerate(js["sectors"]):
        sharp = []
        work = F()
        extra = F()
        for pos, minor in product(product(*GROUPS), range(3)):
            q = dict.fromkeys(g.nodes, 0)
            for site in SITES:
                q[site] = 1
            q[PROBE] = -3 * sector
            for j, u in enumerate(pos):
                q[u] = -3 * (sector if j == minor else 1 - sector)
            z = sp.Matrix([q[u] for u in SITES])
            v = sp.Matrix([1, *z])
            # D G is the actual facing-sum reader. The residual is divergence-free.
            cut = tuple(sum(q[u] for u in group) for group in GROUPS)
            require(
                cut.count(2) == 1 + sector
                and cut.count(-1) == 2 - sector
                and sum(cut) == -q[PROBE],
                "Regional charges",
            )
            require(
                cut.index(-1 if sector else 2) == minor,
                "Identify minority by regional charge",
            )
            p = F(4 if minor == 0 else 1, 162)
            err = F((v.T * T * v)[0])
            work += p * F((z.T * G2 * z)[0]) / 18
            extra += p * err / 18
            require(up(err) == limits[pos, sector, minor], "Radiation")
            sharp.append((q, p, up(err), pos, minor))
        require(
            work == F(target["gradient_mean"])
            and work + extra == F(target["released_work"]),
            "Work",
        )
        require(up(18 * extra) == F(target["residual_norm_upper"]), "RMS norm")
        law = {tuple(q[k] for k in g): p for q, p, *_ in sharp}
        require(len(law) == 81 and sum(law.values()) == 1, "Normalized release")
        for z, p in law.items():
            z1 = list(z)
            z1[0], z1[16] = z1[16], z1[0]
            require(law[tuple(z1)] == p, "Zero bridge preserves weights")
        # The impulse word gives the same cycle correction at both bridge ends.
        require(
            (X[:, 0] - X[:, 2]).is_zero_matrix
            and (Y[:, 1] - Y[:, 3]).is_zero_matrix
            and (Phi[:, 1] - Phi[:, 3]).is_zero_matrix,
            "Identical transverse coordinates under bridge exchange",
        )
        negative = first_control(
            sector, (C, A, L, G, X, q0, edges), js["unshaped_controls"], sharp
        )
        supplied = {
            (a, b): (flag, F(m), F(lo), F(hi))
            for a, b, flag, m, lo, hi in target["seams"]
        }
        exposed = [[] for _ in sharp]
        recovered = {}
        cheaper = []
        for k, (a, b) in enumerate(edges):
            split = (a in SITES) != (b in SITES) and not nx.is_connected(
                g.subgraph(set(SITES) ^ {a, b})
            )
            mean = F()
            d2 = F()
            for id_, (q, p, bound, pos, minor) in enumerate(sharp):
                d = q[b] - q[a]
                y = sum(q[u] * t for u, t in zip(SITES, g_rows[k], strict=True))
                val = d * (2 * y + d) / 18
                mean += p * val
                d2 += p * d * d
                if split and PROBE not in (a, b):
                    old = a if a in SITES else b
                    exposed[id_].append(
                        (val + abs(d) * bound / 9, old, b if a == old else a, q[old])
                    )
            if not d2:
                require(
                    (a, b) not in supplied
                    and {a, b}.isdisjoint(SITES)
                    and (not sector or PROBE not in (a, b)),
                    "Inactive",
                )
                continue
            # Squared norm of the projection onto gradients for this seam.
            transverse = face_inverse * K[k, :].T
            fraction = F((K[k, :] * transverse)[0])
            free = mean - fraction * d2 / 18
            if split and free < 0:
                cheaper.append([a, b, str(free)])
            err = up(d2) * up(18 * extra) / 9
            if (a, b) == (0, 16):
                require(not mean and C[k, :].is_zero_matrix, "Bridge")
                err = F(0)
            else:
                require(mean > err, "Strict threshold")
            recovered[a, b] = (split, mean, mean - err, mean + err)
        require(recovered == supplied, "All first exchanges")
        require(
            cheaper == target["cheaper_relaxed_disconnections"],
            "Independently relaxed endpoint controls",
        )
        require(
            len(recovered) + target["inactive_edges"] == len(edges),
            "All seams accounted",
        )
        costs = sorted(
            (lo, hi, e) for e, (flag, mean, lo, hi) in recovered.items() if lo > 0
        )
        lo, hi, e = costs[0]
        require(
            recovered[e][0]
            and hi < costs[1][0]
            and tuple(target["first_costly_exchange"]) == e
            and list(map(F, target["threshold_interval"])) == [lo, hi],
            "Unique peak",
        )
        # Stronger control. Read each sharp assignment once, then at every
        # registered wait choose its least certified single outward exit.
        informed = [min(row) for row in exposed]
        colour = [min(x for x in row if x[-1] == 1) for row in exposed]

        def strength(exits, sharp=sharp):
            mean = sum(t[0] * v[1] for t, v in zip(exits, sharp, strict=True))
            prob = sum(v[1] for t, v in zip(exits, sharp, strict=True) if t[0] <= 0)
            return {
                "mean_upper": str(mean),
                "mean_decimal": round(float(mean), 12),
                "nonpositive_weight": str(prob),
            }

        coarse = {}
        controls = []
        for key, field in [("position", 3), ("minority", 4)]:
            amount = F()
            intact = F()
            for item in sorted({v[field] for v in sharp}):
                ids = [i for i, v in enumerate(sharp) if v[field] == item]
                best, index = min(
                    (sum(sharp[i][1] * exposed[i][j][0] for i in ids), j)
                    for j in range(len(exposed[0]))
                )
                if key == "minority":
                    denom = sum(sharp[i][1] for i in ids)
                    require(
                        sum(sharp[i][1] for i in ids if exposed[i][index][-1] == 1)
                        == 2 * denom / 3,
                        "Conditional colour transported",
                    )
                    controls.append(
                        (
                            item,
                            *exposed[0][index][1:3],
                            str(best / denom),
                            round(float(best / denom), 12),
                        )
                    )
                amount += best
                if best <= 0:
                    intact += sum(sharp[i][1] for i in ids)
            coarse[key] = {
                "mean_upper": str(amount),
                "mean_decimal": round(float(amount), 12),
                "nonpositive_weight": str(intact),
            }
        require(
            F(coarse["minority"]["mean_upper"]) < 0,
            "Regional feedback beats the unresolved floor",
        )
        require(
            len({(a, b) for _, a, b, *_ in controls}) == (2 if sector else 3),
            "Address count",
        )
        if sector:
            require(
                controls[1][1:3] == controls[2][1:3]
                and all(F(row[3]) < 0 for row in controls),
                "One bit positive-sector rule",
            )
        # One-bit selector between any two fixed disconnection addresses. The
        # input assignment decides which certified upper price is lower.
        pairs = []
        for a in range(len(exposed[0])):
            for b in range(a):
                choice = [min(row[a], row[b]) for row in exposed]
                price = strength(choice)
                pairs.append(
                    (
                        F(price["mean_upper"]),
                        exposed[0][a][1:3],
                        exposed[0][b][1:3],
                        price["nonpositive_weight"],
                    )
                )
        best = min(pairs)
        result.append(
            {
                "sector": sector,
                "active_edges": len(recovered),
                "winner": e,
                "price_interval": [str(lo), str(hi)],
                "gradient_work": str(work),
                "residual_work": str(extra),
                "inactive_edges": len(edges) - len(recovered),
                "unshaped_control": negative,
                "cheaper_relaxed_exits": cheaper,
                "upper_informed": strength(informed),
                "coarse_control": coarse,
                "minority_controls": sorted(controls),
                "two_exits": [round(float(best[0]), 12), *best[1:]],
                "upper_informed_colour": strength(colour),
            }
        )
    return {
        "release": js["release"],
        "level1_manifest_sha256": js["level1_manifest_sha256"],
        "sphere_sha256": js["sphere_sha256"],
        "programme_sha256": js["programme_sha256"],
        "primary_receipt_sha256": digest(HERE / "readings.json"),
        "regions": GROUPS,
        "probe": PROBE,
        "minority_columns": ["group", "from", "to", "conditional_upper", "decimal"],
        "sectors": result,
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--archive", required=True, type=Path)
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    data = json.dumps(comparison(args.archive), indent=2) + "\n"
    path = HERE / "audit.json"
    if args.write:
        path.write_text(data)
    else:
        require(path.read_text() == data, "Changed independent replay")
    for row in json.loads(data)["sectors"]:
        print(row["sector"], row["winner"], row["coarse_control"]["minority"])
