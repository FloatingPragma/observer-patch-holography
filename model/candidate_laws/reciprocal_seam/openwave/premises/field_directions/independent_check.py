"""Third recomputation of the port-vector readout, sharing no code with port_rank.py or collider_check.mjs.

From the RER root:

    python3 -B model/candidate_laws/reciprocal_seam/openwave/premises/field_directions/independent_check.py

Own pieces: enrollment from the archived enrollment bits, the cycle space as the nullspace of the incidence
by Fraction elimination, faces by the dart permutation with an Euler check, unit port vectors from a SymPy
nullspace basis of A - sqrt5 I with the metric 4 (B^T B)^-1 (no coordinates), the mouth-plane normal as a
covector, own arithmetic in Q(sqrt5), the face step as sparse matrices. Registered code is imported for
CELL_SEAMS, native_inputs and ElectricField (cross-checks), and for swap_term and the stock labels (the
charged preparations).

Reports: the ranks over the complete source-free launch space at step zero; the face-circulation ranks at
step zero and through 40 steps, owner by owner; four weakened readers and a planted chord seam; the
identity n . v = c Q at every owner of two charged preparations moved by booked exchanges; the Level 1
first-reading census; the Level 2 ranks over its complete launch space. Writes independent-check.json.
"""
import json
import os
import re
import sys
from collections import Counter, deque
from fractions import Fraction
from hashlib import sha256
from pathlib import Path

import numpy as np
import sympy as sp

RER = Path(os.environ.get("RER_ROOT") or Path(__file__).resolve().parents[6])
sys.path.insert(0, str(RER))
from model.executable_model.carrier import CELL_SEAMS  # noqa: E402
from model.candidate_laws.reciprocal_seam.engine import native_inputs  # noqa: E402
from model.candidate_laws.reciprocal_seam.electric import CHARGE_THIRDS, ElectricField, swap_term  # noqa: E402
from model.experiments.joined_seam.replay import WEAK_DOWN, WEAK_UP  # noqa: E402

HERE = Path(__file__).resolve().parent
RUNS = RER / "model/candidate_laws/reciprocal_seam/runs"
FEDERATION = RER / "model/executable_model/carriers/FEDERATION_LEVEL1.npz"
RELEASE, SEED = "20261203-electric-seams-v1", 2026120113
OUT = {"release": RELEASE, "seed": SEED, "inputs_sha256": {}}


# ------------------------------------------------------------------ own Q(sqrt5) numbers
class R5:
    __slots__ = ("p", "q")   # p + q sqrt5

    def __init__(self, p=0, q=0):
        self.p, self.q = Fraction(p), Fraction(q)

    @staticmethod
    def c(x):
        return x if isinstance(x, R5) else R5(x)

    def __add__(s, o):
        o = R5.c(o)
        return R5(s.p + o.p, s.q + o.q)

    __radd__ = __add__

    def __sub__(s, o):
        o = R5.c(o)
        return R5(s.p - o.p, s.q - o.q)

    def __rsub__(s, o):
        return R5.c(o) - s

    def __neg__(s):
        return R5(-s.p, -s.q)

    def __mul__(s, o):
        o = R5.c(o)
        return R5(s.p * o.p + 5 * s.q * o.q, s.p * o.q + s.q * o.p)

    __rmul__ = __mul__

    def __truediv__(s, o):
        o = R5.c(o)
        n = o.p * o.p - 5 * o.q * o.q
        return s * R5(o.p / n, -o.q / n)

    def __bool__(s):
        return s.p != 0 or s.q != 0

    def __eq__(s, o):
        o = R5.c(o)
        return s.p == o.p and s.q == o.q

    def __float__(s):
        return float(s.p) + float(s.q) * 5 ** 0.5

    def __repr__(s):
        return f"{s.p} + {s.q}*sqrt5"


def from_sympy(x):
    e = sp.expand(sp.radsimp(x))
    q = e.coeff(sp.sqrt(5))
    p = sp.simplify(e - q * sp.sqrt(5))
    assert p.is_rational and q.is_rational, x
    return R5(Fraction(int(p.p), int(p.q)), Fraction(int(q.p), int(q.q)))


def rank(rows):
    """Rank and row-reduced basis of a list of equal-length vectors with Fraction or R5 entries."""
    basis = []
    for row in rows:
        row = list(row)
        for piv, vec in basis:
            if row[piv]:
                k = row[piv]
                row = [x - k * y for x, y in zip(row, vec)]
        piv = next((i for i, x in enumerate(row) if x), None)
        if piv is not None:
            lead = row[piv]
            basis.append((piv, [x / lead for x in row]))
    return len(basis), [v for _, v in basis]


def nullspace(M, ncols):
    """Rational nullspace of a Fraction matrix (list of rows) by reduced row echelon form."""
    M = [list(map(Fraction, r)) for r in M]
    piv_cols, r = [], 0
    for c in range(ncols):
        p = next((i for i in range(r, len(M)) if M[i][c]), None)
        if p is None:
            continue
        M[r], M[p] = M[p], M[r]
        lead = M[r][c]
        M[r] = [x / lead for x in M[r]]
        for i in range(len(M)):
            if i != r and M[i][c]:
                k = M[i][c]
                M[i] = [x - k * y for x, y in zip(M[i], M[r])]
        piv_cols.append(c)
        r += 1
    free = [c for c in range(ncols) if c not in piv_cols]
    basis = []
    for f in free:
        v = [Fraction(0)] * ncols
        v[f] = Fraction(1)
        for i, c in enumerate(piv_cols):
            v[c] = -M[i][f]
        basis.append(v)
    return basis


def archive(level):
    manifest_path = RUNS / "manifest.json"
    manifest_bytes = manifest_path.read_bytes()
    manifest = json.loads(manifest_bytes)
    assert manifest["release"] == RELEASE
    OUT["inputs_sha256"]["runs/manifest.json"] = sha256(manifest_bytes).hexdigest()
    entry = next(r for r in manifest["runs"] if r["level"] == level and r["seed"] == SEED)
    path = RUNS / entry["archive"]
    digest = sha256(path.read_bytes()).hexdigest()
    assert digest == entry["archive_sha256"]
    OUT["inputs_sha256"]["runs/" + entry["archive"]] = digest
    return np.load(path, allow_pickle=False)


# ------------------------------------------------------------------ inputs
z = archive(1)
graph, reverse, mouths, rows = (z[k].astype(int) for k in ("neighbors", "reverse", "mouths", "primary_rows"))
N = len(graph)
enrolled = {(a, s) for a in range(N) for s in range(3)
            if (rows[a, 7] >> s) & 1 and (rows[graph[a, s], 7] >> reverse[a, s]) & 1}
reg_ports, _ = native_inputs(z["neighbors"], z["reverse"], z["primary_rows"])
assert enrolled == {(a, s) for a, links in enumerate(reg_ports) for s, _ in links}
seams = sorted({(min(a, graph[a, s]), max(a, graph[a, s])) for a, s in enrolled})
col = {e: i for i, e in enumerate(seams)}
E_ = len(seams)
deg = Counter(a for a, _ in enrolled)
OUT["chart"] = {"owners": N, "enrolled_seams": E_, "owners_by_enrolled_gateways":
                dict(sorted(Counter(deg.get(a, 0) for a in range(N)).items()))}

# ------------------------------------------------------------------ the port chart against the carrier federation
fed_bytes = FEDERATION.read_bytes()
OUT["inputs_sha256"]["model/executable_model/carriers/FEDERATION_LEVEL1.npz"] = sha256(fed_bytes).hexdigest()
fed = np.load(FEDERATION)
fed_edges = {tuple(sorted(map(int, e))) for e in fed["edges"]}
external = {e for e in fed_edges if e[0] // 12 != e[1] // 12}
OUT["port_chart_check"] = {
    "cells_keep_CELL_SEAMS": all(tuple(sorted((12 * k + p, 12 * k + q))) in fed_edges for k in range(N) for p, q in CELL_SEAMS),
    "external_seams": len(external),
    "every_archived_mouth_pair_is_a_federation_external_seam": all(
        tuple(sorted((12 * a + mouths[a, s], 12 * graph[a, s] + mouths[graph[a, s], reverse[a, s]]))) in external
        for a in range(N) for s in range(3))}

# ------------------------------------------------------------------ slow-band unit port vectors (own route)
A = sp.zeros(12, 12)
for p, q in CELL_SEAMS:
    A[p, q] = A[q, p] = 1
s5 = sp.sqrt(5)
Bs = sp.Matrix.hstack(*(A - s5 * sp.eye(12)).nullspace())
assert Bs.shape == (12, 3)
Mmean = sp.eye(12) - (5 * sp.eye(12) - A) / 60          # the repair mean of thm:rank-three
assert (Mmean * Bs - (1 - (5 - s5) / 60) * Bs).applyfunc(lambda x: sp.simplify(sp.expand(x))) == sp.zeros(12, 3)
Bm = [[from_sympy(Bs[i, j]) for j in range(3)] for i in range(12)]
K = [[sum((Bm[i][a] * Bm[i][b] for i in range(12)), R5()) for b in range(3)] for a in range(3)]


def inv3(m):
    a = [list(r) + [R5(int(i == j)) for j in range(3)] for i, r in enumerate(m)]
    for c in range(3):
        p = next(r for r in range(c, 3) if a[r][c])
        a[c], a[p] = a[p], a[c]
        lead = a[c][c]
        a[c] = [x / lead for x in a[c]]
        for r in range(3):
            if r != c and a[r][c]:
                k = a[r][c]
                a[r] = [x - k * y for x, y in zip(a[r], a[c])]
    return [row[3:] for row in a]


Kinv = inv3(K)
g = [[4 * Kinv[i][j] for j in range(3)] for i in range(3)]      # metric in basis coordinates
ginv = [[K[i][j] / 4 for j in range(3)] for i in range(3)]
b = [Bm[p] for p in range(12)]                                    # unit port vectors in basis coordinates


def mv(m, v):
    return [sum((m[i][j] * v[j] for j in range(3)), R5()) for i in range(3)]


def dot(x, y):
    return sum((R5.c(a) * b_ for a, b_ in zip(x, y)), R5())


def gdot(x, y):
    return dot(x, mv(g, y))


def port_dist():
    d = [[0 if i == j else 9 for j in range(12)] for i in range(12)]
    for p, q in CELL_SEAMS:
        d[p][q] = d[q][p] = 1
    for k in range(12):
        for i in range(12):
            for j in range(12):
                d[i][j] = min(d[i][j], d[i][k] + d[k][j])
    return d


DP = port_dist()
expect = {0: R5(1), 1: R5(0, Fraction(1, 5)), 2: R5(0, Fraction(-1, 5)), 3: R5(-1)}
assert all(gdot(b[p], b[q]) == expect[DP[p][q]] for p in range(12) for q in range(12))
OUT["unit_port_gram_by_port_distance"] = {"0": "1", "1": "1/sqrt5", "2": "-1/sqrt5", "3": "-1"}


def cross(x, y):
    return [x[1] * y[2] - x[2] * y[1], x[2] * y[0] - x[0] * y[2], x[0] * y[1] - x[1] * y[0]]


def sub(x, y):
    return [p - q for p, q in zip(x, y)]


def frame(r, order=(0, 1, 2), ports_of=None):
    m = [int(x) for x in (ports_of if ports_of is not None else mouths)[r]]
    m = [m[i] for i in order]
    pa, pb, pc = (b[x] for x in m)
    nu = cross(sub(pb, pa), sub(pc, pa))                          # a covector vanishing on the mouth plane
    va = dot(nu, pa)
    assert dot(nu, pb) == va and dot(nu, pc) == va
    if float(va) < 0:
        nu, va = [-x for x in nu], -va
    nvec = mv(ginv, nu)
    norm2 = dot(nu, nvec)
    return {"ports": m, "nu": nu, "nvec": nvec, "va": va, "norm2": norm2, "c2": va * va / norm2,
            "c": float(va) / float(norm2) ** 0.5}


frames = {r: frame(r) for r in range(N)}
cls = {r: tuple(sorted((DP[mouths[r, 0]][mouths[r, 1]], DP[mouths[r, 0]][mouths[r, 2]], DP[mouths[r, 1]][mouths[r, 2]])))
       for r in range(N)}
OUT["mouth_classes_and_c_squared"] = [{"mouth_class": list(k[0]), "c_squared": k[1], "owners": n} for k, n in sorted(
    Counter((cls[r], repr(frames[r]["c2"])) for r in range(N)).items())]
f222 = next(frames[r] for r in range(N) if cls[r] == (2, 2, 2))
OUT["c_for_class_222"] = {"c_squared": repr(f222["c2"]), "c": f222["c"],
                          "equals_1/3-2sqrt5/15": f222["c2"] == R5(Fraction(1, 3), Fraction(-2, 15))}
OUT["row_29_owners"] = {str(r): {"mouth_class": list(cls[r]), "c": round(frames[r]["c"], 6)}
                        for r in (10, 11, 9, 6, 7, 4, 8, 13, 15, 36, 21, 5, 2)}


def ranks(r, readings, fr=None):
    """(seam readings, vector, normal, in-plane) ranks of 3-component readings through the port vectors."""
    fr = fr or frames[r]
    k, basis = rank([[Fraction(x) for x in w] for w in readings])
    V = [[sum((R5.c(w[s]) * b[fr["ports"][s]][i] for s in range(3)), R5()) for i in range(3)] for w in basis]
    normal = [[dot(fr["nu"], v)] for v in V]
    scale = dot(fr["nu"], fr["nvec"])
    inplane = [[v[i] - fr["nvec"][i] * nrm[0] / scale for i in range(3)] for v, nrm in zip(V, normal)]
    return (k, rank(V)[0], rank(normal)[0], rank(inplane)[0])


# ------------------------------------------------------------------ incidence, cycle space, faces (own tracer)
Dm = [[0] * E_ for _ in range(N)]
for (a, c_), i in col.items():
    Dm[a][i] += 1
    Dm[c_][i] -= 1
cyc = nullspace(Dm, E_)
OUT["divergence_free_dimension"] = len(cyc)
seen, all_faces = set(), []
for a in range(N):
    for s in range(3):
        if (a, s) in seen:
            continue
        orbit, d = [], (a, s)
        while d not in seen:
            seen.add(d)
            orbit.append(d)
            d = (int(graph[d[0], d[1]]), (int(reverse[d[0], d[1]]) + 1) % 3)
        all_faces.append(orbit)
OUT["all_faces"] = {"count": len(all_faces), "lengths": dict(sorted(Counter(len(f) for f in all_faces).items())),
                    "euler_V_minus_E_plus_F": N - 3 * N // 2 + len(all_faces)}
intact = [tuple(x for x, _ in f) for f in all_faces if all((x, t) in enrolled for x, t in f)]
F_ = len(intact)
OUT["intact_faces"] = {"count": F_, "lengths": dict(sorted(Counter(len(f) for f in intact).items()))}
cols_of_face = []
for f in intact:
    entries = Counter()
    for a, c_ in zip(f, f[1:] + f[:1]):
        entries[col[(min(a, c_), max(a, c_))]] += 1 if a < c_ else -1
    cols_of_face.append(sorted(entries.items()))
assert all(sum(Dm[v][i] * s for i, s in cf) == 0 for cf in cols_of_face for v in range(N))   # D C = 0
OUT["face_boundary_rank"] = rank([[dict(cf).get(i, 0) for i in range(E_)] for cf in cols_of_face])[0]
taps = {r: [(s, col[(min(r, int(graph[r, s])), max(r, int(graph[r, s])))], 1 if r < int(graph[r, s]) else -1)
            for s in range(3) if (r, s) in enrolled] for r in range(N)}


def w_at(r, Et, flip=None):
    w = [Fraction(0)] * 3
    for s, i, sign in taps[r]:
        w[s] = sign * Et[i] * (-1 if flip == s else 1)
    return w


def census(per_owner, owners=range(N)):
    tally = Counter()
    for r in owners:
        tally[(deg.get(r, 0),) + per_owner[r]] += 1
    return [dict(zip(("gateways", "seam_readings", "vector", "normal", "in_plane"), k), owners=v)
            for k, v in sorted(tally.items())]


face_vectors = [[Fraction(dict(cf).get(i, 0)) for i in range(E_)] for cf in cols_of_face]
complete = {r: ranks(r, [w_at(r, v) for v in cyc]) for r in range(N)}
static_faces = {r: ranks(r, [w_at(r, v) for v in face_vectors]) for r in range(N)}
OUT["complete_launch_space_ranks_step_zero"] = census(complete)
OUT["complete_launch_space_owners_with_normal_rank_zero"] = sum(1 for r in range(N) if complete[r][2] == 0)

# ------------------------------------------------------------------ the registered step as sparse matrices
h = Fraction(1, 3)


def step(E, Bf):
    Bf = [Bf[j] - h * sum(s * E[i] for i, s in cols_of_face[j]) for j in range(F_)]
    E = list(E)
    for j in range(F_):
        if Bf[j]:
            for i, s in cols_of_face[j]:
                E[i] += h * s * Bf[j]
    return E, Bf


def run(E0, T):
    E, Bf = list(E0), [Fraction(0)] * F_
    out = [E]
    for _ in range(T):
        E, Bf = step(E, Bf)
        out.append(E)
    return out


def loop_field(face):
    E = [Fraction(0)] * E_
    for a, c_ in zip(face, face[1:] + face[:1]):
        E[col[(min(a, c_), max(a, c_))]] += 3 if a < c_ else -3
    return E


src = (11, 9, 6, 7, 4, 8)
f = next(f for f in intact if set(f) == set(src))
f = f[f.index(11):] + f[:f.index(11)]
assert f == src, f
hist = run(loop_field(src), 6)
OUT["row_29_record_in_e"] = {"5->21": [str(x[col[(5, 21)]] / 3) for x in hist],
                             "2->5": [str(x[col[(2, 5)]] / 3) for x in hist]}
reg = ElectricField(seams, {seams[i]: v for i, v in enumerate(loop_field(src)) if v}, faces=intact)
for t in range(7):
    assert all(reg.read(*seams[i]) == hist[t][i] for i in range(E_)), "matrix step differs from ElectricField"
    reg.step(h)
OUT["matrix_step_equals_registered_ElectricField_through_6_steps"] = True

T = 40
runs = {j: run(loop_field(intact[j]), T) for j in range(F_)}
nonzero_sums = readings_count = 0
dyn_rows, rem_rows = {}, {}
for r in range(N):
    allr, rem = [], []
    for j, series in runs.items():
        for Et in series:
            w = w_at(r, Et)
            readings_count += 1
            if any(w):
                nonzero_sums += sum(w) != 0
                allr.append(w)
                if r not in intact[j]:
                    rem.append(w)
    dyn_rows[r], rem_rows[r] = allr, rem
dynamic = {r: ranks(r, dyn_rows[r]) for r in range(N)}
OUT["face_circulations"] = {
    "ranks_step_zero": census(static_faces),
    "ranks_through_40_steps": census(dynamic),
    "remote_ranks_through_40_steps": census({r: ranks(r, rem_rows[r]) for r in range(N)}),
    "owners_whose_step_zero_ranks_equal_their_ranks_through_40_steps": sum(
        1 for r in range(N) if static_faces[r] == dynamic[r]),
    "owners_with_normal_rank_zero_through_40_steps": sum(1 for r in range(N) if dynamic[r][2] == 0),
    "owner_readings": readings_count, "owner_readings_with_a_nonzero_gateway_sum": nonzero_sums}

# ------------------------------------------------------------------ first readings at the three-gateway receivers
three = [r for r in range(N) if deg.get(r, 0) == 3]
pattern, never = Counter(), 0
for j, series in runs.items():
    for r in three:
        hist_r = [w_at(r, Et) for Et in series]
        lit = [t for t, w in enumerate(hist_r) if any(w)]
        if not lit:
            never += 1
            continue
        first = hist_r[lit[0]]
        pattern[(sum(1 for x in first if x), "zero_sum" if sum(first) == 0 else "nonzero_sum")] += 1
OUT["first_readings"] = {"sources": len(runs), "receivers": len(three), "pairs_never_reached": never,
                         "pairs_with_a_response": sum(pattern.values()),
                         "by_gateways_reading_at_the_first_step": [
                             {"gateways": k[0], "sum": k[1], "pairs": v} for k, v in sorted(pattern.items())]}

# ------------------------------------------------------------------ weakened readers
weak = {"W1_slot_2_sign_flipped_complete_space_normal_rank":
        dict(sorted(Counter(str(ranks(r, [w_at(r, v, flip=2) for v in cyc])[2]) for r in three).items()))}
w2 = Counter()
for r in three:
    rws = []
    for series in runs.values():
        for t in range(1, len(series)):
            w = w_at(r, series[t])
            w[2] = w_at(r, series[t - 1])[2]
            if any(w):
                rws.append(w)
    w2[str(ranks(r, rws)[2])] += 1
weak["W2_slot_2_read_one_step_late_face_circulations_normal_rank"] = dict(sorted(w2.items()))
weak["W3_mouth_labels_rotated_within_owner_complete_space_normal_rank"] = dict(sorted(Counter(
    str(ranks(r, [w_at(r, v) for v in cyc], fr=frame(r, order=(1, 2, 0)))[2]) for r in three).items()))
weak["W4_normal_replaced_by_first_port_complete_space_normal_rank"] = dict(sorted(Counter(
    str(ranks(r, [w_at(r, v) for v in cyc], fr={**frames[r], "nu": mv(g, b[frames[r]["ports"][0]]),
                                                 "nvec": b[frames[r]["ports"][0]]})[2]) for r in three).items()))
OUT["weakened_readers_three_gateway_receivers"] = weak

# ------------------------------------------------------------------ planted chord seam at one owner
r0 = next(r for r in three if cls[r] == (2, 2, 2))
far = next(x for x in range(N) if x != r0 and x not in {int(p) for p in graph[r0]})
Dp = [row + [0] for row in Dm]
Dp[r0][E_] += 1
Dp[far][E_] -= 1
cyc_p = nullspace(Dp, E_ + 1)
OUT["planted_chord_seam"] = {
    "owner": r0, "chord_to": far, "ranks": ["seam_readings", "vector", "normal", "in_plane"],
    "planted": list(ranks(r0, [w_at(r0, v[:E_]) for v in cyc_p])),
    "registered": list(ranks(r0, [w_at(r0, v) for v in cyc]))}


# ------------------------------------------------------------------ charged owners: normal component = c * Q
def charged(home, route, free_steps, traced, avoid):
    """A weak-down charge at `home`, three +1/3 references at the far end of a breadth-first order (outside
    `avoid`), the field
    calibrated to D E = rho along that tree; booked full exchanges along `route`, each followed by free steps.
    Every owner's normal component is compared with c times its charge reading after every operation."""
    stocks = {a: WEAK_UP for a in range(N)}
    stocks[home] = WEAK_DOWN
    nbrs = {a: [int(graph[a, s]) for s in range(3) if (a, s) in enrolled] for a in range(N)}
    order, parent, queue = [home], {home: None}, deque([home])
    while queue:
        x = queue.popleft()
        for y in sorted(nbrs[x]):
            if y not in parent:
                parent[y] = x
                order.append(y)
                queue.append(y)
    assert len(order) == N
    refs = [x for x in order[::-1] if x not in avoid][:3]
    for x in refs:
        stocks[x] = 1
    rho = {a: CHARGE_THIRDS[s] for a, s in stocks.items()}
    assert sum(rho.values()) == 0
    out_to_parent, initial = {}, {}
    children = {a: [c_ for c_ in order if parent.get(c_) == a] for a in range(N)}
    for x in order[::-1]:
        if parent[x] is None:
            continue
        out_to_parent[x] = rho[x] + sum(out_to_parent[c_] for c_ in children[x])
        initial[(x, parent[x])] = out_to_parent[x]
    field = ElectricField(seams, initial, faces=intact)
    assert all(v == rho[a] for a, v in field.divergence().items())
    tally, trace = Counter(), []

    def probe(tag):
        for r in range(N):
            w = [field.read(r, int(graph[r, s])) if (r, s) in enrolled else Fraction(0) for s in range(3)]
            fr = frames[r]
            v = [sum((R5.c(Fraction(w[s])) * b[fr["ports"][s]][i] for s in range(3)), R5()) for i in range(3)]
            val = dot(fr["nu"], v)
            qn = CHARGE_THIRDS[stocks[r]]
            tally["owner_readings"] += 1
            tally["owner_readings_where_the_normal_differs_from_c_times_the_charge"] += not (val == fr["va"] * qn)
            if r in traced and not tag.startswith("free"):
                trace.append({"when": tag, "owner": r, "mouth_class": list(cls[r]), "charge_in_e": str(Fraction(qn, 3)),
                              "unit_normal_component_in_e": round(float(val) / float(fr["norm2"]) ** 0.5 / 3, 6)})

    probe("calibrated start")
    for a, c_ in route:
        term = swap_term(stocks[a], stocks[c_], field.read(a, c_))
        field.apply_term(a, c_, term)
        stocks[a], stocks[c_] = term.left, term.right
        probe(f"after booked exchange {a}-{c_}")
        for k in range(free_steps):
            field.step(h)
            probe(f"after {free_steps} free steps" if k == free_steps - 1 else "free step")
    return {"charge_home": home, "references": refs, "route": [list(p) for p in route], **tally, "trace": trace}


x0, y0 = next((x, y) for x in range(N) if cls[x] == (2, 2, 2)
              for y in sorted(int(graph[x, s]) for s in range(3) if (x, s) in enrolled) if cls[y] == (2, 2, 2))
OUT["charged_preparations"] = [charged(11, [(11, 9), (9, 6)], 3, (11, 9, 6), set(src)),
                               charged(x0, [(x0, y0)], 3, (x0, y0), {x0, y0})]

# ------------------------------------------------------------------ Level 2: ranks over the complete launch space
z2 = archive(2)
graph2, reverse2, mouths2, rows2 = (z2[k].astype(int) for k in ("neighbors", "reverse", "mouths", "primary_rows"))
N2 = len(graph2)
enr2 = {(a, s) for a in range(N2) for s in range(3)
        if (rows2[a, 7] >> s) & 1 and (rows2[graph2[a, s], 7] >> reverse2[a, s]) & 1}
seams2 = sorted({(min(a, graph2[a, s]), max(a, graph2[a, s])) for a, s in enr2})
col2 = {e: i for i, e in enumerate(seams2)}
D2 = [[0] * len(seams2) for _ in range(N2)]
for (a, c_), i in col2.items():
    D2[a][i] += 1
    D2[c_][i] -= 1
cyc2 = nullspace(D2, len(seams2))
tally2 = Counter()
for r in range(N2):
    taps2 = [(s, col2[(min(r, graph2[r, s]), max(r, graph2[r, s]))], 1 if r < graph2[r, s] else -1)
             for s in range(3) if (r, s) in enr2]
    rd = []
    for v in cyc2:
        w = [Fraction(0)] * 3
        for s, i, sign in taps2:
            w[s] = sign * v[i]
        rd.append(w)
    fr = frame(r, ports_of=mouths2)
    k, basis = rank(rd)
    V = [[sum((R5.c(w[s]) * b[fr["ports"][s]][i] for s in range(3)), R5()) for i in range(3)] for w in basis]
    tally2[(len(taps2), k, rank(V)[0], rank([[dot(fr["nu"], v)] for v in V])[0])] += 1
OUT["level_2_complete_launch_space"] = {
    "owners": N2, "enrolled_seams": len(seams2), "divergence_free_dimension": len(cyc2),
    "census": [{"gateways": k[0], "seam_readings": k[1], "vector": k[2], "normal": k[3], "owners": v}
               for k, v in sorted(tally2.items())],
    "owners_with_normal_rank_zero": sum(v for k, v in tally2.items() if k[3] == 0)}


def write_json(path, obj):
    """Indented JSON with every list and every object of scalars on one line."""
    text = json.dumps(obj, indent=1, default=str)
    for left, right in (("[", "]"), ("{", "}")):
        pattern = re.escape(left) + r"\n\s*([^\[\]{}\n]*(?:,\n\s*[^\[\]{}\n]*)*)\n\s*" + re.escape(right)
        text = re.sub(pattern, lambda m: left + ", ".join(re.split(r",\n\s*", m.group(1))) + right, text)
    path.write_text(text + "\n")


write_json(HERE / "independent-check.json", OUT)
print(json.dumps({k: v for k, v in OUT.items() if k != "charged_preparations"}, indent=1, default=str))
for prep in OUT["charged_preparations"]:
    print({k: v for k, v in prep.items() if k != "trace"})
    for row in prep["trace"]:
        print("   ", row)
