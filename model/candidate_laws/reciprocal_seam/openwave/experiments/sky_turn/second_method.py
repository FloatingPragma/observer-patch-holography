"""E06, link 5 of row 06: second method. Float recomputation from the geometry of the icosahedron.

    python3 -B model/candidate_laws/reciprocal_seam/openwave/experiments/sky_turn/second_method.py

It shares no code with sky_turn.py: no registered law module, no imported lifts, no exact field, no SymPy. It reads
data only: the seam list CELL_SEAMS, the port maps and words of the recharting certificate, the chamber record, and
the compiled words and numbers that sky_turn.py wrote to sky-turn.json (run that script first). It rebuilds the
frames from coordinates, the sixty rotations from flags, SU(2) lifts from axis and angle, the unit of face flux
from spinor rays (a different gauge than the twentieth-root exponents of the first method), replays the compiled
words on its own stock and flux ledger, with and without a planted link phase, and compares every deciding number.
Writes second-method.json. Needs NumPy.
"""
import hashlib
import json
import os
import sys
from itertools import combinations
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = Path(os.environ.get("RER_ROOT") or Path(__file__).resolve().parents[6])
sys.path.insert(0, str(ROOT))
from model.executable_model.carrier import CELL_SEAMS  # noqa: E402  (data: the 30 seams)

RS = "model/candidate_laws/reciprocal_seam/"
CERT_PATH = RS + "coupled/gauge/atomic-rechart.json"
CHAMBER_PATH = RS + "openwave/row_02/defect_comparison/electron_decision/chamber.json"
FIRST = json.loads((HERE / "sky-turn.json").read_text())
CERT = json.loads((ROOT / CERT_PATH).read_bytes())
ROWS = CERT["port_maps_and_native_word_witnesses"]
MAPS = [tuple(r["map"]) for r in ROWS]
IDENT = tuple(range(12))
ARRIVAL = 1
SIG = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]], complex)
NB = [[b if a == p else a for a, b in CELL_SEAMS if p in (a, b)] for p in range(12)]
TOL = 1e-10


def val(text):
    return float(eval(str(text).replace("sqrt(5)", "5**0.5"), {"__builtins__": {}}))


def close(a, b):
    return bool(np.max(np.abs(np.asarray(a, float) - np.asarray(b, float))) < TOL)


def compact(value, depth=0):
    """JSON with one key per line; a list without objects stays on one line."""
    pad, end = " " * (depth + 1), " " * depth
    if isinstance(value, dict) and value:
        body = ",\n".join(f"{pad}{json.dumps(str(key))}: {compact(item, depth + 1)}" for key, item in value.items())
        return "{\n" + body + "\n" + end + "}"
    if isinstance(value, list) and any(isinstance(item, dict) for item in value):
        return "[\n" + ",\n".join(pad + json.dumps(item) for item in value) + "\n" + end + "]"
    return json.dumps(value)


# ------------------------------------------------------------ frames from coordinates
def vertex_list(g):
    return [np.array(v, float) for a in (1, -1) for b in (g, -g) for v in ((0, a, b), (a, b, 0), (b, 0, a))]


def own_isomorphism(target_edges):
    """Label the coordinate vertices by the ports of CELL_SEAMS (backtracking)."""
    adj = [[False] * 12 for _ in range(12)]
    for a, b in CELL_SEAMS:
        adj[a][b] = adj[b][a] = True
    tgt = [[False] * 12 for _ in range(12)]
    for a, b in target_edges:
        tgt[a][b] = tgt[b][a] = True
    image = [-1] * 12

    def place(p):
        if p == 12:
            return True
        for x in range(12):
            if x in image[:p]:
                continue
            if all(adj[p][q] == tgt[x][image[q]] for q in range(p)):
                image[p] = x
                if place(p + 1):
                    return True
        image[p] = -1
        return False
    assert place(0)
    return image


PHI = (1 + 5 ** 0.5) / 2
RAW, RAW_CONJ = vertex_list(PHI), vertex_list((1 - 5 ** 0.5) / 2)
EDGES = [(i, j) for i, j in combinations(range(12), 2) if abs(np.linalg.norm(RAW[i] - RAW[j]) - 2) < 1e-9]
ISO = own_isomorphism(EDGES)
V = np.array([RAW[ISO[p]] for p in range(12)])
W = np.array([RAW_CONJ[ISO[p]] for p in range(12)])


def rotation(frame, g):
    R = (frame[list(g)].T @ frame) @ np.linalg.inv(frame.T @ frame)
    assert np.allclose(R @ frame.T, frame[list(g)].T) and np.allclose(R @ R.T, np.eye(3)) and np.linalg.det(R) > 0
    return R


def axis_angle(R):
    ang = np.arccos(np.clip((np.trace(R) - 1) / 2, -1, 1))
    if ang < 1e-9:
        return np.array([0, 0, 1.0]), 0.0
    if abs(ang - np.pi) < 1e-9:
        w, v = np.linalg.eigh((R + R.T) / 2)
        return v[:, -1], np.pi
    n = np.array([R[2, 1] - R[1, 2], R[0, 2] - R[2, 0], R[1, 0] - R[0, 1]]) / (2 * np.sin(ang))
    return n, ang


G2 = next(tuple(r["map"]) for r in ROWS if [2] in r["vertex_generator_words"])
G6 = next(tuple(r["map"]) for r in ROWS if [6] in r["vertex_generator_words"])
ZWORD = next(r["vertex_generator_words"][1] for r in ROWS if tuple(r["map"]) == IDENT)
# handedness: the certificate map of word [2] is a turn by +72 degrees about v_2 (lifts.py of premises/spin_and_exchange, colour block)
n2, a2 = axis_angle(rotation(V, G2))
if np.dot(n2, V[2]) < 0:
    V, W = -V, -W
n2, a2 = axis_angle(rotation(V, G2))
assert np.dot(n2, V[2]) > 0 and abs(np.degrees(a2) - 72) < 1e-9
VH = V / np.linalg.norm(V, axis=1)[:, None]
WH = W / np.linalg.norm(W, axis=1)[:, None]


def lift(frame, g):
    """Principal SU(2) lift (half-angle at most 90 degrees) of the rotation that g induces on a frame."""
    n, ang = axis_angle(rotation(frame, g))
    return np.cos(ang / 2) * np.eye(2) - 1j * np.sin(ang / 2) * np.einsum("i,ijk->jk", n, SIG)


def compose(g, h):
    return tuple(g[h[p]] for p in range(12))


def order(g):
    x, n = g, 1
    while x != IDENT:
        x, n = compose(g, x), n + 1
    return n


def perm(g):
    T = np.zeros((12, 12))
    for p in range(12):
        T[g[p], p] = 1
    return T


def outward_faces():
    faces = []
    for a, b, c in combinations(range(12), 3):
        if b in NB[a] and c in NB[a] and c in NB[b]:
            faces.append((a, b, c) if np.linalg.det(V[[a, b, c]].T) > 0 else (a, c, b))
    assert len(faces) == 20
    return faces


FACES = outward_faces()
HALVES = [g for g in MAPS if order(g) == 2]
PAIRS = [(x, y) for x, y in combinations(HALVES, 2) if compose(x, y) == compose(y, x)]


def main():
    out, cmp = {}, {}
    # 0. the sixty rotations from flags of the geometry equal the certificate maps
    found = set()
    for a in range(12):
        for b in NB[a]:
            e1 = lambda x, y: np.column_stack([VH[x], np.cross(VH[x], VH[y]) / np.linalg.norm(np.cross(VH[x], VH[y])),
                                               np.cross(VH[x], np.cross(VH[x], VH[y])) / np.linalg.norm(np.cross(VH[x], VH[y]))])
            R = e1(a, b) @ e1(0, NB[0][0]).T
            found.add(tuple(int(np.argmax(VH @ (R @ VH[p]))) for p in range(12)))
    out["sixty_rotations_from_flags_equal_the_certificate_maps"] = found == set(MAPS) and len(found) == 60

    # 1. replay of the compiled words on an independent ledger (flux = charge that left the port, in thirds of e)
    words = {tuple(map(int, k.split())): [tuple(map(int, x.split("-"))) for x in w.split()]
             for k, w in FIRST["registered_words"].items()}

    def replay(seq, port):
        stock = [0] * 12
        stock[port] = -3
        flux = {}
        for w in seq:
            for a, b in w:
                moved = stock[a] - stock[b]                    # charge that goes from a to b
                key, sgn = ((a, b), 1) if a < b else ((b, a), -1)
                flux[key] = flux.get(key, 0) + sgn * moved
                stock[a], stock[b] = stock[b], stock[a]
        div = [0] * 12
        for (a, b), f in flux.items():
            div[a] -= f
            div[b] += f
        div[port] += -3
        return stock.index(-3), {k: f for k, f in flux.items() if f}, div == stock

    ok = all(replay([words[g]], p)[0] == g[p] and replay([words[g]], p)[2] for g in MAPS for p in range(12))
    full = sum(replay([words[g]] * order(g), p)[:2] == (p, {}) for g in MAPS if g != IDENT for p in range(12))
    same_order = sum(replay([words[y], words[x]], p)[:2] == replay([words[x], words[y]], p)[:2] for x, y in PAIRS for p in range(12))
    same_addr = sum(replay([words[y], words[x]], p)[0] == replay([words[x], words[y]], p)[0] for x, y in PAIRS for p in range(12))
    zhome = [p for p in range(12) if replay([words[{2: G2, 6: G6}[q]] for q in ZWORD], p)[:2] == (p, {})]
    zaddr = sum(replay([words[{2: G2, 6: G6}[q]] for q in ZWORD], p)[0] == p for p in range(12))
    kser = [replay([words[G2]] * k, ARRIVAL)[:2] == (ARRIVAL, {}) for k in range(1, 11)]
    f2 = FIRST["part2_identity_words"]
    blind = f2["readings_unable_to_fail"]
    out["ledger_replay"] = {"address_follows_the_port_map_and_gauss_holds_all_720": ok,
                            "full_turns_home_with_flux_home": int(full), "opposite_orders_same_address": int(same_addr),
                            "opposite_orders_same_address_and_flux": int(same_order),
                            "central_word_address_home": int(zaddr), "central_word_flux_home_ports": zhome,
                            "k_series_at_the_arrival_port_identical_record": kser}
    cmp["full turns home, flux home (708)"] = (int(full), blind["full_turns_about_one_axis"]["flux_word_home"])
    cmp["opposite orders, same address (180)"] = (int(same_addr), f2["opposite_orders_of_perpendicular_half_turns"]["same_address_both_orders_amplitudes_one"])
    cmp["opposite orders, same flux word (16)"] = (int(same_order), f2["opposite_orders_of_perpendicular_half_turns"]["same_flux_word_both_orders"])
    cmp["central word, address home (12)"] = (int(zaddr), f2["certificate_word_of_the_central_element"]["address_home_amplitude_one"])
    cmp["central word, flux home ports"] = (zhome, f2["certificate_word_of_the_central_element"]["ports_where_the_flux_word_is_home"])
    cmp["k series at the arrival port bright 1 (10)"] = (sum(kser), sum(r["path_meter_bright"] == "1" for r in blind["registered_preparation_k_turns_about_the_arrival_bearing"]["series"]))

    # 2. group identities on the address record: permutation matrices built here from the maps
    T = {g: perm(g) for g in MAPS}
    ident_words = {
        "full turns T^n = 1": all(np.array_equal(np.linalg.matrix_power(T[g], order(g)), np.eye(12)) for g in MAPS),
        "perpendicular half-turns commute": all(np.array_equal(T[x] @ T[y], T[y] @ T[x]) for x, y in PAIRS),
        "central word = 1": np.array_equal(np.linalg.multi_dot([T[{2: G2, 6: G6}[q]] for q in reversed(ZWORD)]), np.eye(12)),
    }
    out["address_record_identity_words"] = {k: bool(v) for k, v in ident_words.items()}
    # 3. census: commutant by SVD, component dimensions from a generic commutant element
    eqs = np.vstack([np.kron(np.eye(12), T[g]) - np.kron(T[g].T, np.eye(12)) for g in (G2, G6)])
    sv = np.linalg.svd(eqs, compute_uv=False)
    comm_dim = int(np.sum(sv < 1e-9))
    rng = np.random.default_rng(6)
    X = rng.normal(size=(12, 12))
    avg = sum(T[g] @ (X + X.T) @ T[g].T for g in MAPS) / 60
    ev = np.round(np.linalg.eigvalsh(avg), 8)
    dims = sorted(int(c) for c in np.unique(ev, return_counts=True)[1])
    span_rank = int(np.linalg.matrix_rank(np.array([T[g].ravel() for g in MAPS])))
    subs = sorted(sum(c) for r in range(len(dims) + 1) for c in combinations(dims, r))
    c3 = FIRST["part3_census"]["address_record_under_the_sixty_turns"]
    out["census"] = {"commutant_dimension": comm_dim, "component_dimensions": dims, "rank_of_span": span_rank,
                     "invariant_subspace_dimensions": subs, "two_dimensional": subs.count(2)}
    cmp["commutant dimension"] = (comm_dim, c3["commutant_dimension"])
    cmp["rank of the span of the sixty matrices"] = (span_rank, c3["rank_of_the_span_of_the_sixty_permutation_matrices"])
    cmp["dimensions of the invariant subspaces"] = (subs, c3["their_dimensions"])
    w5 = np.exp(2j * np.pi / 5)
    eig = np.linalg.eigvals(T[G2])
    mult = {m: int(np.sum(np.abs(eig - w5 ** m) < 1e-8)) for m in range(5)}
    cmp["multiplicities of the turn about the arrival bearing"] = (
        [mult[m] for m in range(5)],
        [FIRST["part3_census"]["turn_about_the_arrival_bearing"]["eigenvalue_exp(2 pi i m/5)_multiplicity"][str(m)] for m in range(5)])

    # 4. address doublets: eigenprojectors by a discrete Fourier sum over powers of the turn
    def mode(m, seed_port):
        P = sum(w5 ** (-m * k) * np.linalg.matrix_power(T[G2], k) for k in range(5)) / 5
        v = P @ np.eye(12)[:, seed_port]
        return v / np.linalg.norm(v)
    near = NB[ARRIVAL][0]
    port = np.eye(12)[:, ARRIVAL].astype(complex)
    doublets = {"arrival port (m=0) with m=1 on the five neighbours": (port, mode(1, near)),
                "m=0 with m=1 on the five neighbours": (mode(0, near), mode(1, near)),
                "m=0 with m=2 on the five neighbours": (mode(0, near), mode(2, near)),
                "m=1 with m=-1 on the five neighbours": (mode(1, near), mode(4, near)),
                "m=2 with m=-2 on the five neighbours": (mode(2, near), mode(3, near))}
    f4 = FIRST["part4_address_doublets_about_the_arrival_bearing"]
    out["address_doublets"] = {}
    for name, (a, b) in doublets.items():
        psi, chi = (a - b) / np.sqrt(2), (a + b) / np.sqrt(2)
        flips = [abs(np.vdot(chi, np.linalg.matrix_power(T[G2], k) @ psi)) ** 2 for k in (1, 2)]
        bright = [(1 + np.vdot(psi, np.linalg.matrix_power(T[G2], k) @ psi).real) / 2 for k in range(1, 11)]
        out["address_doublets"][name] = {"a": [round(float(x), 12) for x in flips], "b": [round(float(x), 12) for x in bright]}
        cmp["(a) " + name] = (flips, [val(x) for x in f4[name]["a_flip_after_one_and_two_turns"]])
        cmp["(b) " + name] = (bright, [val(x) for x in f4[name]["b_bright_k_1_to_10"]])

    # 5. reading (d) on address filter families (a sample), principal phases summed over the twenty outward faces
    carry = {p: next(h for h in MAPS if h[ARRIVAL] == p) for p in range(12)}
    far = next(p for p in range(12) if p not in NB[ARRIVAL] and p != ARRIVAL and G2[p] != p)
    dvals = {}
    for m in range(5):
        vals = set()
        for al, be in ((1, 0), (0, 1), (1, 1), (1, -1), (2, 1), (1, 2j), (0.3, -1.7), (1, 0.4 - 0.9j)):
            psi0 = al * mode(m, near) + be * mode(m, far)
            fam = {p: T[carry[p]] @ psi0 for p in range(12)}
            barg = [np.vdot(fam[a], fam[b]) * np.vdot(fam[b], fam[c]) * np.vdot(fam[c], fam[a]) for a, b, c in FACES]
            if min(abs(z) for z in barg) < 1e-9:
                continue                                   # a vanishing overlap: no phase
            ph = [np.angle(z) for z in barg]
            s = sum(ph) / (2 * np.pi)
            assert abs(s - round(s)) < 1e-8
            vals.add(int(round(s)))
        dvals[m if m < 3 else m - 5] = sorted(vals)
    f5 = FIRST["part5_reading_d_on_address_filter_families"]["families"]
    out["reading_d_address_families_sum_over_2pi"] = {str(k): v for k, v in dvals.items()}
    for k, v in dvals.items():
        cmp[f"(d) address families m={k}: values lie in the set of the first method"] = (
            set(v) <= set(f5[f"m={k}"]["sum_of_face_phases_over_2pi"]), True)
    out["reading_d_all_even"] = all(c % 2 == 0 for v in dvals.values() for c in v)
    # diagnostic: covariant filters of rank two in the address record (two eigenvectors of the turn about the arrival
    # bearing with different characters). The sum over the twenty faces is then no multiple of 2 pi in general.
    rng2, sums = np.random.default_rng(1), []
    fixed_basis = {0: [np.eye(12)[:, ARRIVAL].astype(complex), np.eye(12)[:, 2].astype(complex), mode(0, near), mode(0, far)]}
    for m in range(1, 5):
        fixed_basis[m] = [mode(m, near), mode(m, far)]
    for _ in range(4000):
        m1, m2 = rng2.choice(5, 2, replace=False)
        vecs = []
        for m in (int(m1), int(m2)):
            c = rng2.normal(size=len(fixed_basis[m])) + 1j * rng2.normal(size=len(fixed_basis[m]))
            v = sum(ci * b for ci, b in zip(c, fixed_basis[m]))
            vecs.append(v / np.linalg.norm(v))
        P0 = np.outer(vecs[0], vecs[0].conj()) + np.outer(vecs[1], vecs[1].conj())
        fam = {p: T[carry[p]] @ P0 @ T[carry[p]].T for p in range(12)}
        ph = [np.angle(np.trace(fam[a] @ fam[b] @ fam[c])) for a, b, c in FACES]
        assert max(ph) - min(ph) < 1e-8
        sums.append(sum(ph) / (2 * np.pi))
    sums = np.array(sums)
    out["diagnostic_rank_two_address_filters"] = {
        "seed": 1, "families": len(sums), "sum_over_2pi_min": round(float(sums.min()), 3),
        "sum_over_2pi_max": round(float(sums.max()), 3),
        "within_0.02_of_an_integer": int(np.sum(np.abs(sums - np.round(sums)) < 0.02)),
        "within_0.01_of_1": int(np.sum(np.abs(sums - 1) < 0.01))}
    cmp["(d) every address family gives an even multiple of 2 pi"] = (out["reading_d_all_even"], FIRST["part5_reading_d_on_address_filter_families"]["all_even"])

    # 6. C1: planted type 2 from axis and angle
    U = lift(VH, G2)
    assert abs(np.trace(U).real - 2 * np.cos(np.pi / 5)) < 1e-12
    nperp = np.cross(VH[2], [0.3, -0.5, 0.8])
    nperp /= np.linalg.norm(nperp)
    w_, e_ = np.linalg.eigh(np.einsum("i,ijk->jk", nperp, SIG))
    dn, up = e_[:, 0], e_[:, 1]
    c1 = FIRST["part7_controls"]["C1_planted_type_2_record_code_held"]
    flips = [abs(np.vdot(up, np.linalg.matrix_power(U, k) @ dn)) ** 2 for k in (1, 2)]
    bright = [(1 + np.vdot(dn, np.linalg.matrix_power(U, k) @ dn).real) / 2 for k in range(1, 11)]
    bright_other = [(1 + np.vdot(dn, np.linalg.matrix_power(-U, k) @ dn).real) / 2 for k in range(1, 11)]
    anti = all(np.allclose(lift(VH, x) @ lift(VH, y), -lift(VH, y) @ lift(VH, x)) for x, y in PAIRS)
    Z = np.linalg.multi_dot([lift(VH, {2: G2, 6: G6}[q]) for q in reversed(ZWORD)])
    rays = [np.linalg.eigh(np.einsum("i,ijk->jk", VH[p], SIG))[1][:, 1] for p in range(12)]
    dph = [np.angle(np.vdot(rays[a], rays[b]) * np.vdot(rays[b], rays[c]) * np.vdot(rays[c], rays[a])) for a, b, c in FACES]
    out["C1"] = {"a": [float(x) for x in flips], "b": [float(x) for x in bright], "central_word": float(Z[0, 0].real),
                 "orders_anticommute": bool(anti), "d_sum_over_2pi": float(sum(dph) / (2 * np.pi))}
    cmp["C1 (a)"] = (flips, [val(x) for x in c1["a_flip_after_one_and_two_turns"]])
    cmp["C1 (b)"] = (bright, [val(x) for x in c1["b_bright_k_1_to_10"]])
    cmp["C1 (b) other lift"] = (bright_other, [val(x) for x in c1["b_bright_k_1_to_10_other_lift"]["values"]])
    cmp["C1 central word = -1"] = (bool(np.allclose(Z, -np.eye(2))), c1["b_prime_certificate_word_equals_minus_identity"])
    cmp["C1 two half-turns = -1 on all 15 axes"] = (
        bool(all(np.allclose(lift(VH, g) @ lift(VH, g), -np.eye(2)) for g in HALVES)),
        c1["b_prime_two_half_turns_equal_minus_identity_on_all_15_axes_both_lifts"])
    two = sum(replay([words[g]] * 2, p)[:2] == (p, {}) for g in HALVES for p in range(12))
    cmp["two half-turns: complete sharp record home (180)"] = (
        int(two), blind["two_half_turns_about_one_axis"]["complete_sharp_record_home_amplitude_one"])
    cmp["C1 orders anticommute"] = (bool(anti), c1["b_prime_opposite_orders_anticommute_on_all_15_pairs"])
    cmp["C1 (d) per face over pi/10"] = ([min(dph) * 10 / np.pi, max(dph) * 10 / np.pi], [c1["d_face_phase_in_units_of_pi_over_10"]] * 2)
    # the address doublet m = 2, -2 reads as the planted record under its other lift, at every k
    cmp["address doublet m=2,-2 equals C1 other lift in (b)"] = (
        [val(x) for x in f4["m=2 with m=-2 on the five neighbours"]["b_bright_k_1_to_10"]], bright_other)

    # 7. C2: the weak block from the conjugate frame (rotation of the conjugate frame, lifted)
    Uw = lift(WH, G2)
    nz = np.cross(WH[2], [0.3, -0.5, 0.8])
    nz /= np.linalg.norm(nz)
    w_, e_ = np.linalg.eigh(np.einsum("i,ijk->jk", nz, SIG))
    lo, hi = e_[:, 0], e_[:, 1]
    c2 = FIRST["part7_controls"]["C2_declared_weak_lift"]
    wfl = [abs(np.vdot(hi, np.linalg.matrix_power(Uw, k) @ lo)) ** 2 for k in (1, 2)]
    stay = abs(np.vdot(lo, Uw @ lo)) ** 2
    wrays = [np.linalg.eigh(np.einsum("i,ijk->jk", WH[p], SIG))[1][:, 1] for p in range(12)]
    wph = [np.angle(np.vdot(wrays[a], wrays[b]) * np.vdot(wrays[b], wrays[c]) * np.vdot(wrays[c], wrays[a])) for a, b, c in FACES]
    out["C2"] = {"a": [float(x) for x in wfl], "c_stay": float(stay), "d_sum_over_2pi": float(sum(wph) / (2 * np.pi))}
    cmp["C2 (a)"] = (wfl, [val(x) for x in c2["a_flip_after_one_and_two_turns"]])
    cmp["C2 (c) code charge -e after the first turn"] = (stay, val(c2["c_code_charge_minus_e_probability_after_the_first_turn"]))
    cmp["C2 (d) per face over pi/10"] = ([min(wph) * 10 / np.pi, max(wph) * 10 / np.pi], [c2["d_face_phase_in_units_of_pi_over_10"]] * 2)

    # 8. C3: one unit of face flux from spinor rays (a gauge different from the first method)
    M = np.zeros((12, 12), complex)
    for a, b in CELL_SEAMS:
        z = np.vdot(rays[a], rays[b])
        M[a, b], M[b, a] = z / abs(z), np.conj(z) / abs(z)        # M[a, b]: amplitude of the hop b -> a
    loops = [np.angle(M[c, a] * M[b, c] * M[a, b]) for a, b, c in FACES]       # a -> c -> b -> a
    levels, mult = np.unique(np.round(np.linalg.eigvalsh(M), 6), return_counts=True)

    def magnetic(g):
        Ug = lift(VH, g)
        Tm = np.zeros((12, 12), complex)
        for p in range(12):
            z = np.vdot(rays[g[p]], Ug @ rays[p])
            assert abs(abs(z) - 1) < 1e-9
            Tm[g[p], p] = z
        assert np.allclose(Tm @ M, M @ Tm)
        return Tm
    signs = [np.allclose(magnetic(x) @ magnetic(y), -magnetic(y) @ magnetic(x)) for x, y in PAIRS]
    Bv = np.linalg.eigh(M)[1][:, -2:]
    blk = Bv.conj().T @ magnetic(G2) @ Bv
    half = float(np.degrees(np.arccos(np.clip(abs(np.trace(blk)) / 2, 0, 1))))
    c3r = FIRST["part7_controls"]["C3_planted_unit_of_face_flux"]
    booked, comp = c3r["through_the_booked_words_alone"], c3r["with_compensator_phases_that_R_applies_a_commissioned_operation"]
    out["C3"] = {"e_sum_over_2pi": float(sum(loops) / (2 * np.pi)), "levels": {str(float(a)): int(b) for a, b in zip(levels, mult)},
                 "magnetic_turns_orders_anticommute_all_15": bool(all(signs)), "lowest_band_half_angle": half}
    cmp["C3 (e) sum over 2 pi, booked loops"] = (sum(loops) / (2 * np.pi), val(booked["e_loop_reader"]["sum_of_loop_phases_over_2pi_reader_H"]))
    cmp["C3 hopping levels (5 decimals)"] = ([round(float(a), 5) for a in sorted(levels)],
                                              [round(float(k), 5) for k in sorted(map(float, comp["hopping_levels_and_multiplicities_float"]))])
    cmp["C3 multiplicities"] = (sorted(int(b) for b in mult), sorted(comp["hopping_levels_and_multiplicities_float"].values()))
    cmp["C3 with compensator phases: opposite orders differ by -1 (180 of 180)"] = (
        bool(all(signs)), comp["b_prime_opposite_orders"]["orders_differ_by_ten_twentieths"] == 180)
    cmp["C3 with compensator phases: lowest band half-angle"] = (half, comp["lowest_band_half_angle_of_the_72_degree_turn_degrees"])

    # 8b. planted link phases through the booked words alone: this ledger follows the charged stock along the
    # compiled words and multiplies the hop amplitudes. The unit of face flux is the spinor-ray gauge above; the
    # sign is -1 on seam (0, 1). A closed loop reads the same phase in every gauge.
    def follow(seq, port, hop):
        at, amp = port, 1.0 + 0j
        for w in seq:
            for a, b in w:
                if at == a:
                    amp, at = amp * hop(a, b), b
                elif at == b:
                    amp, at = amp * hop(b, a), a
        return at, amp

    def twentieth(z):
        k = int(round(np.angle(z) * 10 / np.pi)) % 20
        assert abs(z - np.exp(1j * np.pi * k / 10)) < 1e-9
        return k

    gens = {2: G2, 6: G6}
    fx, fy = (tuple(m) for m in FIRST["records_on_file"]["that_pair_of_half_turns"])

    def battery(hop):
        orders = [0] * 20
        for x, y in PAIRS:
            for p in range(12):
                (ea, za), (eb, zb) = follow([words[y], words[x]], p, hop), follow([words[x], words[y]], p, hop)
                assert ea == eb
                orders[twentieth(za * np.conj(zb))] += 1
        return {"orders": orders,
                "central": [twentieth(follow([words[gens[q]] for q in ZWORD], p, hop)[1]) for p in range(12)],
                "on_file": [twentieth(follow([words[fx], words[fy], words[fx][::-1], words[fy][::-1]], p, hop)[1])
                            for p in range(12)],
                "two": sum(twentieth(follow([words[g]] * 2, p, hop)[1]) == 0 for g in HALVES for p in range(12)),
                "full": sum(twentieth(follow([words[g]] * order(g), p, hop)[1]) == 0
                            for g in MAPS if g != IDENT for p in range(12))}

    def first_battery(block):
        counts = block["opposite_orders"]["exponent_difference_counts"]
        return {"orders": [counts.get(str(e), 0) for e in range(20)],
                "central": block["certificate_word_exponent_per_port"],
                "on_file": block["commutator_loop_of_the_pair_on_file_exponent_per_port"],
                "two": block["two_half_turns_about_one_axis_at_plus_one"][0],
                "full": block["full_turns_about_one_axis_at_plus_one"][0]}

    names = {"orders": "opposite orders, counts per twentieth", "central": "central word, twentieths per port",
             "on_file": "commutator loop of the pair on file, twentieths per port",
             "two": "two half-turns about one axis at +1 (180)", "full": "full turns about one axis at +1 (708)"}
    checks = FIRST["part8_reader_checks"]
    for label, hop, block in (
            ("planted unit of face flux, booked words alone", lambda a, b: M[b, a], booked),
            ("planted sign on seam (0, 1), booked words alone", lambda a, b: -1.0 if {a, b} == {0, 1} else 1.0,
             checks["planted_link_sign_on_seam_0_1"])):
        mine, first = battery(hop), first_battery(block)
        out[label] = {"opposite_orders_at_plus_one_and_minus_one": [mine["orders"][0], mine["orders"][10]],
                      "central_word_twentieths_per_port": mine["central"],
                      "commutator_loop_of_the_pair_on_file_twentieths_per_port": mine["on_file"],
                      "two_half_turns_at_plus_one": int(mine["two"]), "full_turns_at_plus_one": int(mine["full"])}
        for key, name in names.items():
            cmp[f"{label}: {name}"] = (mine[key], first[key])

    # 8c. the word of the turn about the arrival bearing without its last term, and the pair on file, own ledger
    short = words[G2][:-1]
    where = list(range(12))
    for a, b in short:
        where[a], where[b] = where[b], where[a]
    short_map = [where.index(origin) for origin in range(12)]
    cut = checks["word_of_the_turn_about_the_arrival_bearing_without_its_last_term"]
    cmp["truncated word: port map"] = (short_map, cut["port_map"])
    cmp["truncated word: one of the sixty port maps"] = (tuple(short_map) in MAPS, cut["is_one_of_the_sixty_port_maps"])
    cmp["truncated word: record from the arrival port identical at k = 1 to 5"] = (
        all(replay([short] * k, ARRIVAL)[:2] == (ARRIVAL, {}) for k in range(1, 6)),
        cut["record_from_the_arrival_port_identical_at_k_1_to_5"])
    pair = FIRST["records_on_file"]["that_pair_with_the_registered_electric_exchange"]
    ab = [replay([words[fx], words[fy]], q) for q in range(12)]
    ba = [replay([words[fy], words[fx]], q) for q in range(12)]
    cmp["pair on file: ports where the two orders reach the same address"] = (
        sum(u[0] == v[0] for u, v in zip(ab, ba)), pair["two_orders_reach_the_same_address"])
    cmp["pair on file: ports where the two orders leave the same flux word"] = (
        sum(u[1] == v[1] for u, v in zip(ab, ba)), pair["two_orders_leave_the_same_flux_word"])
    cmp["pair on file: seams changed by order a then b from the arrival port"] = (
        [list(k) for k in sorted(ab[ARRIVAL][1])], pair["from_the_arrival_port_seams_changed_by_order_a_then_b"])
    cmp["pair on file: seams changed by order b then a from the arrival port"] = (
        [list(k) for k in sorted(ba[ARRIVAL][1])], pair["from_the_arrival_port_seams_changed_by_order_b_then_a"])

    # 9. the chamber
    rec = json.loads((ROOT / CHAMBER_PATH).read_bytes())
    A = np.zeros((12, 12))
    for a, b in CELL_SEAMS:
        A[a, b] = A[b, a] = 1
    rows = np.vstack([A + np.eye(12), np.eye(12)[rec["external_mouths"]]])
    _, s, vt = np.linalg.svd(rows)
    D = vt[np.sum(s > 1e-9):].T
    assert D.shape[1] == 2
    proj = D @ D.T
    keep = [g for g in MAPS if np.allclose(proj @ T[g] @ D, T[g] @ D)]
    tr = sorted((order(g), int(round(np.trace(D.T @ T[g] @ D)))) for g in keep)
    modev = np.array(rec["unnormalized_mode"], float)
    modev /= np.linalg.norm(modev)
    assert np.allclose(proj @ modev, modev)
    third = tuple(rec["identity_controls"]["stock_permutation_after_one_third_turn"])
    returns = [float(modev @ np.linalg.matrix_power(T[third], k) @ modev) for k in (1, 2, 3)]
    other = D @ np.array([[0, -1], [1, 0]]) @ (D.T @ modev)
    cflips = [float((other @ np.linalg.matrix_power(T[third], k) @ modev) ** 2) for k in (1, 2)]
    entry_turn = next(g for g in MAPS if order(g) == 5 and g[rec["entry"]] == rec["entry"])
    ser = [(float((modev @ np.linalg.matrix_power(T[entry_turn], k) @ modev) ** 2),
            float((other @ np.linalg.matrix_power(T[entry_turn], k) @ modev) ** 2),
            float((1 + modev @ np.linalg.matrix_power(T[entry_turn], k) @ modev) / 2)) for k in range(1, 11)]
    orbit5 = int(np.linalg.matrix_rank(np.hstack([np.linalg.matrix_power(T[entry_turn], k) @ D for k in range(5)]), tol=1e-9))
    orbit60 = int(np.linalg.matrix_rank(np.hstack([T[g] @ D for g in MAPS]), tol=1e-9))
    c6 = FIRST["part6_chamber"]
    out["chamber"] = {"turns_keeping_the_doublet": len(keep), "orders_and_traces": tr, "returns": returns,
                      "flips_120": cflips, "orbit_dimensions": [orbit5, orbit60]}
    cmp["chamber: turns that keep the doublet"] = (len(keep), c6["turns_that_map_the_doublet_into_itself"]["count_of_sixty"])
    cmp["chamber: return overlaps"] = (returns, [val(x) for x in c6["turn_of_120_degrees_about_the_mouth_axis"]["return_overlap_after_1_2_3_turns"]])
    cmp["chamber: flips under 120 degrees"] = (cflips, [val(x) for x in c6["turn_of_120_degrees_about_the_mouth_axis"]["fixed_analyzer_flip_after_1_and_2_turns"]])
    cmp["chamber: smallest records"] = ([orbit5, orbit60], [c6["smallest_record_containing_the_doublet"]["under_the_72_degree_turn_about_the_entry_bearing"],
                                                           c6["smallest_record_containing_the_doublet"]["under_all_sixty_turns"]])
    es = c6["turn_of_72_degrees_about_the_entry_bearing_on_the_recorded_mode"]["series"]
    cmp["chamber: 72 degree series (stay, flip, bright)"] = (
        [x for row in ser for x in row],
        [val(r[k]) for r in es for k in ("analyzer_reads_the_prepared_outcome", "analyzer_flip", "path_meter_bright")])
    # spin 1/2 on the six turns that keep the doublet: same Bloch character
    bloch = all(abs(abs(np.trace(D.T @ T[g] @ D)) ** 2 - abs(np.trace(lift(VH, g))) ** 2) < 1e-9 for g in keep)
    cmp["chamber: Bloch character equals spin 1/2 on those turns"] = (
        bool(bloch), c6["turns_that_map_the_doublet_into_itself"]["bloch_character_equals_that_of_a_spin_half_doublet_on_these_turns"])

    def clean(x):
        if isinstance(x, (bool, np.bool_)):
            return bool(x)
        if isinstance(x, (int, np.integer)):
            return int(x)
        if isinstance(x, (float, np.floating)):
            return round(float(x), 12) + 0.0                   # + 0.0 writes a rounded negative zero as 0.0
        if isinstance(x, (list, tuple, set)):
            return [clean(y) for y in (sorted(x) if isinstance(x, set) else x)]
        if isinstance(x, dict):
            return {k: clean(y) for k, y in x.items()}
        return x

    def whole(x):
        return (isinstance(x, int) and not isinstance(x, bool)) or (isinstance(x, list) and all(whole(y) for y in x))

    def agree(mine, first):
        mine, first = clean(mine), clean(first)
        if isinstance(mine, bool) or isinstance(first, bool):
            return bool(mine) == bool(first)
        if whole(mine):
            return mine == first
        return close(mine, first)

    table = {name: [agree(mine, first), clean(mine), clean(first)] for name, (mine, first) in cmp.items()}
    result = {"release": FIRST["release"], "manifest_sha256": FIRST["manifest_sha256"], "release_data_read": False, "seed": 6,
              "seed_use": "seed 6: one random symmetric matrix for the generic commutant element of the census; seed 1: "
                          "the random rank-two filter families of the diagnostic; no deciding reading depends on either",
              "inputs_sha256": {p: hashlib.sha256((ROOT / p).read_bytes()).hexdigest() for p in
                                (CERT_PATH, CHAMBER_PATH, "model/executable_model/carrier.py")},
              "sky_turn_json_sha256": hashlib.sha256((HERE / "sky-turn.json").read_bytes()).hexdigest(),
              "compared": len(table), "all_agree": all(row[0] for row in table.values()), "tolerance": TOL,
              "comparison_columns": ["agree", "second method", "first method"], "comparison": table, "details": clean(out)}
    text = compact(result) + "\n"
    assert json.loads(text) == json.loads(json.dumps(result))
    (HERE / "second-method.json").write_text(text)
    print(json.dumps({"compared": len(table), "all_agree": result["all_agree"],
                      "disagreements": [k for k, row in table.items() if not row[0]]}, indent=1))
    for k, row in table.items():
        print(("ok   " if row[0] else "DIFF ") + k)


if __name__ == "__main__":
    main()
