"""Independent recomputation of the mirror comparison of one native strict birth (row 25), in complex doubles.

From the RER root, with NumPy and SciPy (the registered reader imports SciPy; a few seconds):

    python3 -B model/candidate_laws/reciprocal_seam/openwave/experiments/mirror_birth/independent_check.py

It shares no code of the computation with the other scripts of this folder (the writer of the result file is
result_file.py, which holds no part of the law and no reader). It uses only registered code of the law:
oriented_cell_frames (frames), CELL_SEAMS (seam graph), port_pulses (the registered turn pulses), weak_pointers
(the registered terminal pair reader), repair_terms and swap_term. Everything else (automorphisms, orientation,
intertwiner solves, booked return, the arms of the comparison) is written here.

Sections
  A  code maps: for each of the 120 relabellings, nullity of the linear and antilinear intertwiner systems for the
     generators H_p = P_p - Q_p, then with the code charge reader; does the space hold an invertible element
  B  the registered strict write and exchange under the solved antiunitary maps
  C  turn records on the 157 registered trials: native arm against two reflected arms
       mirror arm         turn at sigma(p) with the opposite exposure sign
       same-exposure arm  turn at sigma(p) with the same exposure sign
     analyzers of both arms: X conj(A) X^dagger, computed, not assumed
  D  geometry of the turn: the weak block of a turn is a rotation of the weak Bloch vector about w_p; the
     reflection S' that carries w_p to w_sigma(p) conjugates it into the rotation about w_sigma(p) by -t
  E  orientation of the face triples in the two Galois-conjugate frames; sign counts of the port-labelled
     differences of the same-exposure arm for the law with exchanged frames and the law with conjugate projectors
  F  can the comparison of the mirror arm fail? weakened mirror arms, changed laws, dwell pi
Writes independent-check.json beside this file.
"""
import itertools
import json
import os
import sys
from pathlib import Path

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
ROOT = Path(os.environ.get("RER_ROOT") or Path(__file__).resolve().parents[6])
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(HERE))
import numpy as np  # noqa: E402

from result_file import compact, header, write  # noqa: E402

from model.experiments.joined_seam.current_epoch import oriented_cell_frames  # noqa: E402
from model.executable_model.carrier import CELL_SEAMS  # noqa: E402
from model.candidate_laws.reciprocal_seam.electric import CHARGE_THIRDS, repair_terms, swap_term  # noqa: E402
from model.candidate_laws.reciprocal_seam.openwave.row_02.defect_comparison.blind_spectroscopy.phase_access import \
    port_pulses  # noqa: E402
from model.candidate_laws.reciprocal_seam.coupled.electric_audit import weak_pointers  # noqa: E402

INPUTS = ("model/experiments/joined_seam/current_epoch.py", "model/executable_model/carrier.py",
          "model/candidate_laws/reciprocal_seam/electric.py", "model/experiments/joined_seam/replay.py",
          "model/candidate_laws/reciprocal_seam/openwave/row_02/defect_comparison/blind_spectroscopy/phase_access.py",
          "model/candidate_laws/reciprocal_seam/coupled/electric_audit.py")
GENERATOR_SEED = 7          # for generic elements of a solution space; no reported count depends on it
TOL = 1e-9
PAULI = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]], complex)

V, W = (np.array(m.evalf(), dtype=float).T for m in oriented_cell_frames())
V /= np.linalg.norm(V, axis=1)[:, None]
W /= np.linalg.norm(W, axis=1)[:, None]


def cross(u):
    x, y, z = u
    return np.array([[0, -z, y], [z, 0, -x], [-y, x, 0]])


def projectors(colour_frame, weak_frame, conjugate=False):
    out = []
    for v, w in zip(colour_frame, weak_frame):
        P = (np.eye(3) - np.outer(v, v) - 1j * cross(v)) / 2
        Q = (np.eye(2) + np.einsum("i,ijk->jk", w, PAULI)) / 2
        out.append((P.conj(), Q.conj()) if conjugate else (P, Q))
    return out


def gen(P, Q):
    H = np.zeros((5, 5), complex)
    H[:3, :3], H[3:, 3:] = P, -Q
    return H


PROJ = projectors(V, W)
H = [gen(P, Q) for P, Q in PROJ]
QC = np.diag(CHARGE_THIRDS[1:6]).astype(complex)

# registered pulses against the generator: pulse = exp(i t H) blockwise
REG = port_pulses((V, W))
for p in range(12):
    for s in (1, -1):
        c, wk = REG[p, s]
        vals, vecs = np.linalg.eigh(H[p])
        U = vecs @ np.diag(np.exp(1j * s * np.pi / 6 * vals)) @ vecs.conj().T
        assert np.allclose(U[:3, :3], c, atol=1e-12) and np.allclose(U[3:, 3:], wk, atol=1e-12)

# ---------------------------------------------------------------- automorphisms of the seam graph (own search)
ADJ = np.zeros((12, 12), bool)
for a, b in CELL_SEAMS:
    ADJ[a, b] = ADJ[b, a] = True


def automorphisms():
    out = []

    def extend(img):
        k = len(img)
        if k == 12:
            out.append(tuple(img))
            return
        for c in range(12):
            if c in img:
                continue
            if all(ADJ[k, j] == ADJ[c, img[j]] for j in range(k)):
                extend(img + [c])
    extend([])
    return out


MAPS = automorphisms()
assert len(MAPS) == 120


def frame_map(g, frame):
    S, *_ = np.linalg.lstsq(frame, frame[list(g)], rcond=None)      # rows: frame[p] @ S = frame[g(p)]
    S = S.T
    assert np.allclose(frame @ S.T, frame[list(g)], atol=1e-10)
    return S


DET = {g: round(float(np.linalg.det(frame_map(g, V)))) for g in MAPS}
assert sorted(DET.values()).count(-1) == 60

# ---------------------------------------------------------------- A: intertwiner solves


def system(g, antilinear, charge):
    rows = []
    for p in range(12):
        L = H[p].conj() if antilinear else H[p]
        R = H[g[p]]
        rows.append(np.kron(np.eye(5), L.T) - np.kron(R, np.eye(5)))      # row-major vec(X L - R X)
    if charge:
        rows.append(np.kron(np.eye(5), QC.T) - np.kron(QC, np.eye(5)))
    return np.vstack(rows)


def nullspace(M):
    u, s, vh = np.linalg.svd(M)
    rank = int((s > TOL).sum())
    return vh[rank:].conj()


def invertible_in(basis, rng):
    if len(basis) == 0:
        return False
    for _ in range(5):
        c = rng.normal(size=len(basis)) + 1j * rng.normal(size=len(basis))
        X = np.tensordot(c, basis, 1).reshape(5, 5)
        if np.linalg.svd(X, compute_uv=False).min() > 1e-6:
            return True
    return False


rng = np.random.default_rng(GENERATOR_SEED)
tally = {}
solved = {}
for g in MAPS:
    for antilinear in (False, True):
        for charge in (False, True):
            N = nullspace(system(g, antilinear, charge))
            key = (DET[g], "antilinear" if antilinear else "linear", "with charge" if charge else "generators")
            inv = invertible_in(N, rng)
            tally.setdefault(key, {}).setdefault(f"dim {len(N)}, invertible {inv}", 0)
            tally[key][f"dim {len(N)}, invertible {inv}"] += 1
            if charge and inv:
                solved.setdefault((g, antilinear), N)
A = {f"{'proper' if k[0] == 1 else 'improper'} / {k[1]} / {k[2]}": v for k, v in sorted(tally.items())}
keep_charge = {"unitary": [list(g) for (g, al) in solved if not al],
               "antiunitary": [list(g) for (g, al) in solved if al]}
INVERSION = tuple(int(np.argmin(np.linalg.norm(V + V[p], axis=1))) for p in range(12))
A_inv = {kind: len(nullspace(system(INVERSION, kind == "antilinear", ch)))
         for kind in ("linear", "antilinear") for ch in (False,)}
A_inv_charge = {kind: len(nullspace(system(INVERSION, kind == "antilinear", True))) for kind in ("linear", "antilinear")}


def unitary_rep(N):
    """A unitary element of a solution space of block scalars (colour block, weak block)."""
    for _ in range(20):
        c = rng.normal(size=len(N)) + 1j * rng.normal(size=len(N))
        X = np.tensordot(c, N, 1).reshape(5, 5)
        X[:3, :3] /= np.linalg.svd(X[:3, :3], compute_uv=False).max()
        X[3:, 3:] /= np.linalg.svd(X[3:, 3:], compute_uv=False).max()
        if np.allclose(X @ X.conj().T, np.eye(5), atol=1e-9):
            return X
    raise RuntimeError("no unitary representative")


MIRRORS = {tuple(g): unitary_rep(N) for (g, al), N in solved.items() if al}
assert len(MIRRORS) == 2

# ---------------------------------------------------------------- B: strict write and exchange
UP, DOWN, VAC, DBL = 4, 5, 0, 6


def stock_map(X):
    """Map on the seven labels: vacancy 1, code X, double det of the weak block."""
    M = np.zeros((7, 7), complex)
    M[0, 0] = 1
    M[1:6, 1:6] = X
    M[6, 6] = np.linalg.det(X[3:, 3:])
    return M


def write_vector(left, right):
    """Registered strict write as a vector over (collar, flux, A label, B label)."""
    out = {}
    for t in repair_terms(left, right):
        key = (t.collar, t.flux)
        vec = out.setdefault(key, np.zeros((7, 7), complex))
        vec[t.left, t.right] += complex(t.amplitude)
    return out


B = {}
for g, X in MIRRORS.items():
    M = stock_map(X)
    ok = True
    for left, right in ((DBL, VAC), (VAC, DBL)):
        native = write_vector(left, right)
        # antiunitary image of the input basis state: M conj(e_left) x M conj(e_right) = M[l,l] M[r,r] e_l e_r
        phase_in = M[left, left] * M[right, right]
        for key, vec in native.items():
            image = M @ vec.conj() @ M.T                      # (M x M) K applied to the output
            ok &= np.allclose(image, phase_in * vec, atol=1e-12)
    # exchange: swap commutes with M x M for every M
    sw_ok = all(swap_term(a, b).left == b and swap_term(a, b).right == a for a in range(7) for b in range(7))
    B[str(list(g))] = {"write_carried_with_collar_and_flux_unchanged": bool(ok), "exchange_is_a_label_swap": sw_ok,
                       "code_map_is_diagonal": bool(np.allclose(X, np.diag(np.diag(X)), atol=1e-9)),
                       "weak_diagonal_over_its_first_entry":
                           (np.round(np.diag(X[3:, 3:]) / X[3, 3], 9).real + 0.0).tolist(),
                       "colour_diagonal_over_its_first_entry":
                           (np.round(np.diag(X[:3, :3]) / X[0, 0], 9).real + 0.0).tolist()}

# ---------------------------------------------------------------- C: turn records
MENU = [[]] + [[(p, s)] for p in range(12) for s in (1, -1)] + \
       [[(a, 1), (b, 1)] for a, b in itertools.permutations(range(12), 2)]


def weak_unitary(word, proj=PROJ, angle=np.pi / 6):
    U = np.eye(2, dtype=complex)
    for p, s in word:
        Q = proj[p][1]
        U = (np.eye(2) + np.expm1(-1j * s * angle) * Q) @ U
    return U


def after_return(left, right, U):
    """Registered strict write, then the booked return (swap_term, turn U at B on the delivered half,
    swap_term back). Returns {(collar, flux): 2x2 amplitude matrix over (A weak level, B weak level)}."""
    sectors = {}
    for t in repair_terms(left, right):
        s1 = swap_term(t.left, t.right, t.flux)
        i = s1.right - UP
        for k in (0, 1):
            s2 = swap_term(s1.left, UP + k, s1.flux)
            psi = sectors.setdefault((t.collar, s2.flux), np.zeros((2, 2), complex))
            psi[s2.left - UP, s2.right - UP] += complex(t.amplitude) * U[k, i]
    return sectors


def reading(sectors, EA, EB):
    """Seam unread: expectation of EA (A) times EB (B), summed over collar and flux sectors."""
    return sum(np.einsum("ab,ac,bd,cd->", psi.conj(), EA, EB, psi).real for psi in sectors.values())


def table(sectors, axesA, axesB):
    return np.array([[reading(sectors, a, b) for b in axesB] for a in axesA])


def mirror_axes(X):
    Xw = X[3:, 3:]
    return [Xw @ s.conj() @ Xw.conj().T for s in PAULI]


C = {}
REG_CHECK = 0.0
for g, X in MIRRORS.items():
    Ax = mirror_axes(X)
    res = {}
    for prep, (left, right) in (("double at A", (DBL, VAC)), ("double at B", (VAC, DBL))):
        nat = [table(after_return(left, right, weak_unitary(w)), PAULI, PAULI) for w in MENU]
        same = [table(after_return(left, right, weak_unitary([(g[p], s) for p, s in w])), Ax, Ax) for w in MENU]
        mirror = [table(after_return(left, right, weak_unitary([(g[p], -s) for p, s in w])), Ax, Ax) for w in MENU]
        # registered reader on the same native trials (pulses from port_pulses, full 5 x 5)
        unit = []
        for w in MENU:
            U5 = np.eye(5, dtype=complex)
            for st in w:
                c, wk = REG[st]
                U5 = np.block([[c, np.zeros((3, 2))], [np.zeros((2, 3)), wk]]) @ U5
            unit.append(U5)
        effects = np.array([np.kron(a, b) for a in PAULI for b in PAULI])
        reg = weak_pointers(np.array(unit), effects, left == DBL, True)
        REG_CHECK = max(REG_CHECK, float(np.max(np.abs(np.array(nat) - reg))))

        def count(other, idx):
            diffs = [np.abs(nat[i] - other[i]) for i in idx]
            return {"trials_with_a_difference": int(sum((d > 1e-12).any() for d in diffs)),
                    "entries_that_differ": int(sum((d > 1e-12).sum() for d in diffs)),
                    "largest": float(max(d.max() for d in diffs))}
        groups = {"idle": [0], "single": list(range(1, 25)), "pairs": list(range(25, 157))}
        res[prep] = {"mirror_arm": {k: count(mirror, v) for k, v in groups.items()},
                     "same_exposure_arm": {k: count(same, v) for k, v in groups.items()}}
        if prep == "double at A":
            i1 = MENU.index([(1, 1)])
            res[prep]["named_turn_B_port_1_A_Z_B_Y_P_equal_signs"] = {
                "native": (1 + nat[i1][2, 1]) / 2, "mirror_arm": (1 + mirror[i1][2, 1]) / 2,
                "same_exposure_arm": (1 + same[i1][2, 1]) / 2}
    C[str(list(g))] = {"fixed_ports": [p for p in range(12) if g[p] == p], **res}
C["registered_weak_pointers_vs_own_reader_max_abs"] = REG_CHECK

# ---------------------------------------------------------------- D: the turn as a rotation of the weak Bloch vector


def bloch_rotation(U):
    """SO(3) matrix R with U (n.sigma) U^dagger = (R n).sigma."""
    return np.array([[0.5 * np.trace(PAULI[i] @ U @ PAULI[j] @ U.conj().T).real for j in range(3)] for i in range(3)])


D = {}
for g, X in MIRRORS.items():
    Sw = frame_map(g, W)                     # reflection carried by the weak frame
    Xw = X[3:, 3:]
    # the antiunitary code map acts on weak Bloch vectors by Sw
    bloch_ok = all(np.allclose(Xw @ (n @ PAULI.reshape(3, 4)).reshape(2, 2).conj() @ Xw.conj().T,
                               ((Sw @ n) @ PAULI.reshape(3, 4)).reshape(2, 2), atol=1e-12)
                   for n in np.eye(3))
    rows = {"det_Sw": round(float(np.linalg.det(Sw))), "XK_reflects_weak_Bloch_vectors_by_Sw": bool(bloch_ok)}
    worst_minus, plus_matches, least_plus = 0.0, 0, 9.0
    for p in range(12):
        Rn = bloch_rotation(weak_unitary([(p, 1)]))
        image = Sw @ Rn @ Sw.T                                       # mirror image of the native rotation
        worst_minus = max(worst_minus, float(np.abs(image - bloch_rotation(weak_unitary([(g[p], -1)]))).max()))
        gap = float(np.abs(image - bloch_rotation(weak_unitary([(g[p], 1)]))).max())
        plus_matches += gap < 1e-12
        least_plus = min(least_plus, gap)
    rows["max over p of |Sw R(p, +pi/6) Sw^-1 - R(sigma(p), -pi/6)|"] = worst_minus
    rows["ports p where Sw R(p, +pi/6) Sw^-1 equals R(sigma(p), +pi/6)"] = plus_matches
    rows["smallest max-entry gap to R(sigma(p), +pi/6)"] = least_plus

    def pulse5(p, s):
        c, wk = REG[p, s]
        return np.block([[c, np.zeros((3, 2))], [np.zeros((2, 3)), wk]])
    rows["XK carries the registered pulse(p, +pi/6) to pulse(sigma(p), -pi/6) for all 12 ports"] = bool(all(
        np.allclose(X @ pulse5(p, 1).conj() @ X.conj().T, pulse5(g[p], -1), atol=1e-12) for p in range(12)))
    rows["... and to pulse(sigma(p), +pi/6) for some port"] = bool(any(
        np.allclose(X @ pulse5(p, 1).conj() @ X.conj().T, pulse5(g[p], 1), atol=1e-12) for p in range(12)))
    D[str(list(g))] = rows

# ---------------------------------------------------------------- E: face orientations and changed laws
faces = [f for f in itertools.combinations(range(12), 3) if ADJ[f[0], f[1]] and ADJ[f[1], f[2]] and ADJ[f[0], f[2]]]
assert len(faces) == 20
agree = sum(np.sign(np.linalg.det(V[list(f)])) == np.sign(np.linalg.det(W[list(f)])) for f in faces)
E = {"faces": 20, "faces_whose_triple_orientation_agrees_between_the_two_frames": int(agree)}


def port_labelled(proj, frame, g, X):
    """Native minus same-exposure-arm difference of the correlation of port-frame axis q (A) with r (B), single
    turns."""
    Ax = mirror_axes(X)
    out = []
    for w in MENU[1:25]:
        nat = table(after_return(DBL, VAC, weak_unitary(w, proj)), PAULI, PAULI)
        mir = table(after_return(DBL, VAC, weak_unitary([(g[p], s) for p, s in w], proj)), Ax, Ax)
        Dm = nat - mir
        out.extend(frame[q] @ Dm @ frame[r] for q in range(12) for r in range(12))
    return np.array(out)


gx = [g for g in MIRRORS if g[0] == 0 and g[3] == 3][0]
Xx = MIRRORS[gx]
reg = port_labelled(PROJ, W, gx, Xx)
exc_proj = projectors(W, V)
con_proj = projectors(V, W, conjugate=True)
# the code map must carry the changed laws as well
for proj in (exc_proj, con_proj):
    Hs = [gen(P, Q) for P, Q in proj]
    assert all(np.allclose(Xx @ Hs[p].conj() @ Xx.conj().T, Hs[gx[p]], atol=1e-10) for p in range(12))
exc = port_labelled(exc_proj, V, gx, Xx)
conj_frame = W * np.array([1, -1, 1])
con = port_labelled(con_proj, conj_frame, gx, Xx)
nz = np.abs(reg) > 1e-12
E["port_labelled_single_turn_settings"] = int(len(reg))
E["registered_settings_with_a_difference"] = int(nz.sum())
for name, other in (("exchanged_frames", exc), ("conjugate_projectors", con)):
    both = nz & (np.abs(other) > 1e-12)
    E[name] = {"reversed": int((both & (np.sign(reg) != np.sign(other))).sum()),
               "kept": int((both & (np.sign(reg) == np.sign(other))).sum()),
               "exact_negative": int((both & np.isclose(reg, -other, atol=1e-12)).sum())}

# ---------------------------------------------------------------- F: can the comparison of the mirror arm fail?


def arm_counts(g, X, keep_exposure, proj=PROJ, angle=np.pi / 6, reflect_axes=True, shuffle=None):
    """Trials (of 157) and table entries on which the native arm differs from a reflected arm, double at A."""
    Ax = mirror_axes(X) if reflect_axes else list(PAULI)
    gg = list(g)
    if shuffle:
        a, b = shuffle
        gg = [b if q == a else a if q == b else q for q in gg]
    sgn = 1 if keep_exposure else -1
    n_trials = n_entries = 0
    for w in MENU:
        nat = table(after_return(DBL, VAC, weak_unitary(w, proj, angle)), PAULI, PAULI)
        other = table(after_return(DBL, VAC, weak_unitary([(gg[p], sgn * s) for p, s in w], proj, angle)), Ax, Ax)
        d = np.abs(nat - other) > 1e-12
        n_trials += bool(d.any())
        n_entries += int(d.sum())
    return {"trials_with_a_difference_of_157": n_trials, "entries_that_differ": n_entries}


F = {}
for g, X in MIRRORS.items():
    F[str(list(g))] = {
        "mirror_arm_with_weak_axes_left_unreflected": arm_counts(g, X, False, reflect_axes=False),
        "mirror_arm_with_ports_1_and_2_exchanged_after_the_reflection": arm_counts(g, X, False, shuffle=(1, 2)),
        "conjugate_projectors_mirror_arm": arm_counts(g, X, False, proj=con_proj),
        "exchanged_frames_mirror_arm": arm_counts(g, X, False, proj=exc_proj),
        "exchanged_frames_same_exposure_arm": arm_counts(g, X, True, proj=exc_proj),
        "dwell_pi_mirror_arm": arm_counts(g, X, False, angle=np.pi),
        "dwell_pi_same_exposure_arm": arm_counts(g, X, True, angle=np.pi),
    }

result = {**header(INPUTS),
          "note": "complex doubles; shares no code of the computation with the other scripts of this folder; a "
                  "difference counts above 1e-12",
          "generator_seed_for_generic_elements_of_a_solution_space": GENERATOR_SEED,
          "A_code_maps": A, "A_maps_keeping_the_charge_reader": keep_charge,
          "A_port_inversion_nullity_generators": A_inv, "A_port_inversion_nullity_with_charge": A_inv_charge,
          "B_write_and_exchange": B, "C_turn_records": C, "D_turn_geometry": D,
          "E_faces_and_changed_laws": E, "F_weakened_arms_and_changed_laws": F}
write("independent-check.json", json.loads(json.dumps(result, default=float)))
print(compact({k: v for k, v in result.items() if k != "inputs_sha256"}))
