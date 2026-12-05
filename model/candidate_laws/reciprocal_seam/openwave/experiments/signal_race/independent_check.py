"""Independent recomputation of the signal race, with other charts, carriers and reception rules.

From the RER root, after race.mjs (NumPy and SciPy; Node for the registered wiring):

    python3 -B model/candidate_laws/reciprocal_seam/openwave/experiments/signal_race/independent_check.py [--collider PATH]

PATH is the collider checkout (default: the folder large-defect-collider beside the RER checkout). The script
shares no code with lib.mjs, race.mjs, exact_check.mjs or second_method.py. Inputs: the wiring, stations,
ranges and chain chart of registered collider code (registered_wiring.mjs, which this script runs), the
registered Python ElectricField of electric.py as the exact stepper to compare with, and the one-way times
of race.json for the comparison. Own code: faces by exhaustive cycle search, orientation by propagation,
clusters by union-find, an exact and a float face stepper, a narrowband reader with several reception
rules, fits and harmonics.

It adds what race.mjs does not hold:
  * the reception rule varied on the sphere with every gateway enrolled: envelope peak at carriers of 16,
    32 and 8 records, the half rise of the envelope, the greatest raw change and two detector floors;
  * weakened readers: the first-receipt range in place of the chain range, shuffled bearings, shuffled labels;
  * a third declared face chart on the registered enrollment, the simple-face chart: every face of the
    enrolled graph as it lies on the sphere whose boundary walk passes no owner twice.
Writes independent-check.json beside this file.
"""
import argparse
import hashlib
import json
import os
import subprocess
import sys
from fractions import Fraction
from pathlib import Path

import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import eigsh

HERE = Path(__file__).resolve().parent
RER = Path(os.environ.get("RER_ROOT") or Path(__file__).resolve().parents[6])
sys.path.insert(0, str(RER))
from model.candidate_laws.reciprocal_seam.electric import ElectricField as RegisteredField  # noqa: E402

parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
parser.add_argument("--collider", type=Path, default=RER.parent / "large-defect-collider", help="checkout of the Large Defect Collider")
COLLIDER = parser.parse_args().collider
RELEASE = "20261203-electric-seams-v1"
ELECTRIC = RER / "model/candidate_laws/reciprocal_seam/electric.py"
WINDOW, DRAWS, RNG_SEED = 160, 2000, 20261206
digest = lambda path: hashlib.sha256(Path(path).read_bytes()).hexdigest()
sig = lambda x, digits=6: None if x != x else float(f"{float(x):.{digits}g}")

WIRING = json.loads(subprocess.run(["node", str(HERE / "registered_wiring.mjs"), str(COLLIDER)], check=True, capture_output=True, text=True).stdout)
RACE = json.loads((HERE / "race.json").read_text())
rng = np.random.default_rng(RNG_SEED)


# ------------------------------------------------------------------ graph
def graph(prep):
    d = WIRING["preparations"][prep]
    n = d["owners"]
    peers = np.array(d["peers"]).reshape(n, 3)
    seam_id, ends = {}, []
    for a in range(n):
        for s in range(3):
            b = peers[a, s]
            if b >= 0 and a < b:
                seam_id[(a, int(b))] = len(ends)
                ends.append((a, int(b)))
    nbrs = [[int(b) for b in peers[a] if b >= 0] for a in range(n)]
    return d, n, peers, seam_id, ends, nbrs


def key(a, b):
    return (a, b) if a < b else (b, a)


def short_cycles(n, nbrs, lengths=(5, 6)):
    """Every simple cycle of 5 or 6 enrolled seams, once, as an owner tuple starting at its least owner."""
    found = set()
    L = max(lengths)
    for v in range(n):
        stack = [(v, (v,))]
        while stack:
            here, path = stack.pop()
            for w in nbrs[here]:
                if w == v and len(path) in lengths and path[1] < path[-1]:
                    found.add(path)
                elif w > v and w not in path and len(path) < L:
                    stack.append((w, path + (w,)))
    return sorted(found)


def orient(cycles, seam_id):
    """Signed boundary of each cycle, orientations made consistent: a seam shared by two faces is walked
    in opposite directions. Propagated by breadth-first search over faces that share a seam."""
    walks = []
    for c in cycles:
        walks.append([(c[k], c[(k + 1) % len(c)]) for k in range(len(c))])
    faces_of = {}
    for f, w in enumerate(walks):
        for a, b in w:
            faces_of.setdefault(key(a, b), []).append(f)
    flip = [None] * len(walks)
    bad = 0
    for start in range(len(walks)):
        if flip[start] is not None:
            continue
        flip[start] = False
        queue = [start]
        while queue:
            f = queue.pop()
            for a, b in walks[f]:
                dir_f = (a < b) != flip[f]
                for g in faces_of[key(a, b)]:
                    if g == f:
                        continue
                    ga = next((x, y) for x, y in walks[g] if key(x, y) == key(a, b))
                    dir_g_raw = ga[0] < ga[1]
                    want = not dir_f  # opposite traversal
                    need_flip = dir_g_raw != want
                    if flip[g] is None:
                        flip[g] = need_flip
                        queue.append(g)
                    elif flip[g] != need_flip:
                        bad += 1
    rows, cols, vals = [], [], []
    for f, w in enumerate(walks):
        for a, b in w:
            sgn = (1 if a < b else -1) * (-1 if flip[f] else 1)
            rows.append(seam_id[key(a, b)])
            cols.append(f)
            vals.append(sgn)
    C = sp.csr_matrix((vals, (rows, cols)), shape=(len(seam_id), len(walks)), dtype=float)
    return C, walks, flip, bad


def clusters(C):
    """Union-find over faces that share a seam."""
    nf = C.shape[1]
    parent = list(range(nf))

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x
    Cc = C.tocsr()
    for s in range(C.shape[0]):
        fs = Cc.indices[Cc.indptr[s]:Cc.indptr[s + 1]]
        for g in fs[1:]:
            ra, rb = find(fs[0]), find(g)
            if ra != rb:
                parent[ra] = rb
    lab = np.array([find(x) for x in range(nf)])
    _, lab = np.unique(lab, return_inverse=True)
    return lab, np.bincount(lab)


def greatest(C):
    """Greatest eigenvalue of the curl, from a fixed start vector."""
    start = np.cos(1.7 * np.arange(C.shape[1]) + 0.3)
    return float(eigsh((C.T @ C).astype(float), k=1, which="LA", return_eigenvectors=False, tol=1e-10, v0=start)[0])


# ------------------------------------------------------------------ steppers
def float_run(C, E0, h, steps_per_record, records, watch):
    """B -= h C^T E, then E += h C B. Returns E on the watched seams at every record."""
    CT = C.T.tocsr()
    E = E0.copy()
    B = np.zeros((C.shape[1], E.shape[1]))
    rec = np.zeros((records + 1, len(watch), E.shape[1]))
    rec[0] = E[watch]
    for n in range(1, records + 1):
        for _ in range(steps_per_record):
            B -= h * (CT @ E)
            E += h * (C @ B)
        rec[n] = E[watch]
    return rec


def exact_sparse_run(C, launch, steps, h=Fraction(1, 3)):
    """Own exact stepper on dictionaries of Fractions. Yields the dictionary E after each step."""
    Cc, CT = C.tocsc(), C.tocsr()
    E = {s: Fraction(int(v)) for s, v in launch.items() if v}
    B = {}
    for _ in range(steps):
        touched = set(B)
        for s in E:
            touched.update(CT.indices[CT.indptr[s]:CT.indptr[s + 1]].tolist())
        for f in touched:
            seams = Cc.indices[Cc.indptr[f]:Cc.indptr[f + 1]]
            sg = Cc.data[Cc.indptr[f]:Cc.indptr[f + 1]]
            circ = sum((int(g) * E.get(int(s), 0) for s, g in zip(seams, sg)), Fraction(0))
            v = B.get(f, Fraction(0)) - h * circ
            if v:
                B[f] = v
            else:
                B.pop(f, None)
        for f, v in B.items():
            seams = Cc.indices[Cc.indptr[f]:Cc.indptr[f + 1]]
            sg = Cc.data[Cc.indptr[f]:Cc.indptr[f + 1]]
            for s, g in zip(seams, sg):
                s = int(s)
                E[s] = E.get(s, 0) + int(g) * h * v
        E = {s: v for s, v in E.items() if v}
        yield E


def exact_check(C, walks, flip, launch_vec, ends, steps):
    """The own exact stepper and the own float stepper against the registered ElectricField of electric.py,
    on every seam at every step. The registered constructor takes every face of the chart."""
    faces = []
    for f, w in enumerate(walks):
        owners = [a for a, _ in w]
        faces.append(tuple(owners[::-1]) if flip[f] else tuple(owners))
    launch = {ends[s]: Fraction(int(v)) for s, v in enumerate(launch_vec) if v}
    reg = RegisteredField(list(ends), launch, faces=faces)
    mine = exact_sparse_run(C, {s: v for s, v in enumerate(launch_vec) if v}, steps)
    E = launch_vec[:, None].astype(float)
    B = np.zeros((C.shape[1], 1))
    CT = C.T.tocsr()
    worst_float, compared = 0.0, 0
    for n in range(1, steps + 1):
        reg.step(Fraction(1, 3))
        Em = next(mine)
        B -= (CT @ E) / 3
        E += (C @ B) / 3
        for s, (a, b) in enumerate(ends):
            r = reg.read(a, b)
            m = Em.get(s, Fraction(0))
            assert r == m, (n, s, r, m)
            worst_float = max(worst_float, abs(float(r) - E[s, 0]))
            compared += 1
    return {"faces_taken_by_the_registered_constructor": len(faces), "steps": steps, "seam_readings_compared": compared,
            "own_exact_stepper_equals_the_registered_step": True, "greatest_difference_of_the_float_stepper_in_thirds": sig(worst_float, 3)}


# ------------------------------------------------------------------ reader
def envelope(series, period, sigma=8.0):
    """series: (seams, records). Gaussian window (no truncation), carrier exp(-i w n)."""
    w = 2 * np.pi / period
    n = np.arange(series.shape[1])
    G = np.exp(-(n[None, :] - n[:, None]) ** 2 / (2 * sigma ** 2)) * np.exp(-1j * w * n)[None, :]
    a = series @ G.T
    return (np.abs(a) ** 2).sum(axis=0), a


def peak_time(I):
    k = int(np.argmax(I))
    if k == 0 or k == len(I) - 1 or not I[k] > 0:
        return np.nan
    lo, mid, hi = np.log(I[k - 1:k + 2])
    return k + (lo - hi) / (2 * (lo - 2 * mid + hi))


def half_rise(I):
    amp = np.sqrt(I)
    k = int(np.argmax(amp))
    target = amp[k] / 2
    for t in range(1, k + 1):
        if amp[t] >= target:
            return t - 1 + (target - amp[t - 1]) / (amp[t] - amp[t - 1])
    return np.nan


RULES = {"peak16": "envelope peak, carrier of 16 records, window of 8", "halfrise16": "envelope reaches half its greatest, carrier of 16 records",
         "peak8": "envelope peak, carrier of 8 records, window of 4", "peak32": "envelope peak, carrier of 32 records, window of 16",
         "rawpeak": "greatest raw change, no filter", "floor1000": "first reading of at least 1/1000 e", "floor9": "first reading of at least 1/9 e"}


def readers(change):
    """change: (seams, records) relative to the launch. Returns one-way times under several reception rules."""
    out = {}
    I16, _ = envelope(change, 16)
    out["peak16"] = peak_time(I16)
    out["halfrise16"] = half_rise(I16)
    out["peak8"] = peak_time(envelope(change, 8, 4.0)[0])
    out["peak32"] = peak_time(envelope(change, 32, 16.0)[0])
    raw = np.abs(change).max(axis=0)
    out["rawpeak"] = float(np.argmax(raw)) if raw.max() > 0 else np.nan
    above = np.nonzero(raw >= 3 / 1000)[0]
    out["floor1000"] = float(above[0]) if len(above) else np.nan
    above = np.nonzero(raw >= 3 / 9)[0]
    out["floor9"] = float(above[0]) if len(above) else np.nan
    return out


def fit_harmonics(x, y, theta, draws=DRAWS):
    """Least squares with an intercept, the relative misfit, its harmonics of orders 2, 4 and 6 in the bearing
    and the 95th percentile of each harmonic over bearings drawn at random."""
    keep = np.isfinite(y)
    x, y, theta = x[keep], y[keep], theta[keep]
    A = np.stack([np.ones_like(x), x], 1)
    (c0, c1), *_ = np.linalg.lstsq(A, y, rcond=None)
    mis = y / (c0 + c1 * x) - 1
    amp = lambda th, k: 2 * abs(np.mean(mis * np.exp(1j * k * th)))
    res = {"pairs": int(len(x)), "slope": sig(c1), "intercept": sig(c0), "mean_misfit": sig(np.mean(np.abs(mis)), 4), "worst_misfit": sig(np.max(np.abs(mis)), 4)}
    harmonics, chance = [], []
    for k in (2, 4, 6):
        rnd = np.sort([amp(rng.uniform(0, 2 * np.pi, len(x)), k) for _ in range(draws)])
        harmonics.append(sig(amp(theta, k), 4))
        chance.append(sig(rnd[int(np.ceil(0.95 * draws)) - 1], 4))
    res["harmonics_2_4_6_of_the_misfit"], res["from_random_bearings_95th_percentile"] = harmonics, chance
    return res


OUT = {"schema": "reciprocal_seam.signal_race.independent_check.v1", "release": RELEASE, "seed": WIRING["seed"],
       "inputs_sha256": {**WIRING["digests"], "electric.py": digest(ELECTRIC), "race.json": digest(HERE / "race.json")},
       "declarations": {"window_in_records": WINDOW, "step": "1/3", "face_steps_per_record": 1, "launch": "one unit of e around each face that passes the launching owner",
                        "reception_rules": RULES, "draws_of_random_bearings": DRAWS, "seed_of_the_draws": RNG_SEED}}
assert RACE["seed"] == WIRING["seed"] and RACE["release"] == RELEASE

# ------------------------------------------------------------------ the ring chart on both preparations
for prep in ("every_gateway_enrolled", "registered_enrollment"):
    d, n, peers, seam_id, ends, nbrs = graph(prep)
    stations = d["stations"]
    m = len(stations)
    A = stations[0]
    assert stations == RACE["preparations"][prep]["stations"]
    res = {"owners": n, "enrolled_seams": len(ends), "observer_A": A}
    cycles = short_cycles(n, nbrs)
    C, walks, flip, bad = orient(cycles, seam_id)
    lab, sizes = clusters(C)
    chart = {"faces": len(cycles), "faces_by_number_of_seams": {str(L): sum(1 for c in cycles if len(c) == L) for L in (5, 6)},
             "orientation_conflicts": bad, "clusters_of_faces_that_share_a_seam": int(len(sizes)), "largest_cluster": int(sizes.max())}
    # faces through an owner: faces whose walk visits it
    faces_at = {}
    for f, c in enumerate(cycles):
        for a in c:
            faces_at.setdefault(a, []).append(f)
    Cr = C.tocsr()

    def launch_vector(owner):
        v = np.zeros(len(ends))
        for f in faces_at.get(owner, []):
            v += 3 * C[:, f].toarray().ravel()
        return v
    own_seams = [[seam_id[key(a, int(b))] for b in peers[a] if b >= 0] for a in stations]
    lv = launch_vector(A)
    chart["launch_of_A"] = {"faces": len(faces_at.get(A, [])), "loaded_seams": int((lv != 0).sum()), "own_seams_loaded": int(sum(lv[s] != 0 for s in own_seams[0]))}
    chart["sizes_of_the_clusters_of_the_faces_of_A"] = sorted({int(sizes[lab[f]]) for f in faces_at.get(A, [])})
    A_lab = {int(lab[f]) for f in faces_at.get(A, [])}
    readable = 0
    for j in range(1, m):
        fs = set()
        for s in own_seams[j]:
            fs.update(Cr.indices[Cr.indptr[s]:Cr.indptr[s + 1]].tolist())
        if any(int(lab[f]) in A_lab for f in fs):
            readable += 1
    chart["reflectors_with_a_seam_in_a_cluster_of_A"] = readable
    chart["stations_without_a_face"] = sum(1 for a in stations if not faces_at.get(a))
    # the exact steppers against the registered Python ElectricField (electric.py) on this chart, launch of A
    chart["against_the_registered_electric_py"] = exact_check(C, walks, flip, lv, ends, 12 if prep == "every_gateway_enrolled" else 40)
    chart["greatest_curl_eigenvalue"] = sig(greatest(C), 8)

    # float runs from every station on the ring chart
    watch = sorted({s for ss in own_seams for s in ss})
    pos = {s: k for k, s in enumerate(watch)}
    E0 = np.stack([launch_vector(a) for a in stations], 1)
    rec = float_run(C, E0, 1 / 3, 1, WINDOW, watch)
    times = {}
    reached = np.zeros((m, m), bool)
    for i in range(m):
        for j in range(m):
            if i == j:
                continue
            ser = rec[:, [pos[s] for s in own_seams[j]], i].T
            ch = ser - ser[:, :1]
            if not np.any(ch != 0):
                continue
            reached[i, j] = True
            for k_, v in readers(ch).items():
                times.setdefault(k_, np.full((m, m), np.nan))[i, j] = v
    chart["reflectors_of_A_that_read_a_change"] = int(reached[0].sum())
    chart["pairs_that_read_a_change_both_ways"] = int(sum(reached[i, j] and reached[j, i] for i in range(m) for j in range(i + 1, m)))
    res["ring_chart"] = chart
    if prep == "every_gateway_enrolled":
        # own one-way envelope-peak delays against those of race.json
        rows = RACE["preparations"][prep]["table_of_all_pairs"]["rows"]
        diff = max(max(abs(r[11] - times["peak16"][r[0], r[1]]), abs(r[12] - times["peak16"][r[1], r[0]])) for r in rows)
        res["greatest_difference_of_a_one_way_envelope_peak_from_race_mjs_in_records"] = sig(diff, 3)
        ch200 = d["chains"]["200"]
        rng200 = np.array(ch200["range"]).reshape(m, m)
        x, y = np.array(ch200["x"]), np.array(ch200["y"])
        iu = np.triu_indices(m, 1)
        theta = np.arctan2(y[iu[1]] - y[iu[0]], x[iu[1]] - x[iu[0]])
        first = np.array(d["first"]).reshape(m, m)
        fits = {}
        for name, T in times.items():
            two = (T + T.T)[iu]
            fits[name] = fit_harmonics(rng200[iu], two, theta)
        fits["J"] = fit_harmonics(rng200[iu], (2 * first)[iu].astype(float), theta)
        res["two_way_time_against_the_chain_range_at_T_200_all_pairs"] = {RULES.get(name, "J, the journal first receipt"): value for name, value in fits.items()}
        # weakened readers
        two = (times["peak16"] + times["peak16"].T)[iu]
        res["weakened_readers"] = {
            "F at the envelope peak against the first-receipt range": fit_harmonics(first[iu].astype(float), two, theta),
            "F at the envelope peak, bearings shuffled": fit_harmonics(rng200[iu], two, rng.permutation(theta)),
            "J, bearings shuffled": fit_harmonics(rng200[iu], (2 * first)[iu].astype(float), rng.permutation(theta)),
            "F at the envelope peak, reflector labels shuffled": fit_harmonics(rng200[iu], rng.permutation(two), theta),
        }
        # row of A
        rowx = rng200[0, 1:]
        th0 = np.arctan2(y[1:] - y[0], x[1:] - x[0])
        res["two_way_time_against_the_chain_range_at_T_200_row_of_A"] = {RULES[name]: fit_harmonics(rowx, (T + T.T)[0, 1:], th0) for name, T in times.items()}
        # order on the declared calendar
        J = 2 * first
        ratio = two / J[iu]
        res["two_way_time_of_F_at_the_envelope_peak_per_two_way_time_of_J"] = [sig(ratio.min()), sig(ratio.max())]
        res["pairs_with_F_at_the_envelope_peak_between_J_and_twice_J"] = int(((ratio > 1) & (ratio < 2)).sum())
    OUT[prep] = res

# ------------------------------------------------------------------ the walk chart and the simple-face chart on the registered enrollment
d, n, peers, seam_id, ends, nbrs = graph("registered_enrollment")
back = np.array(d["back"]).reshape(n, 3)
on = peers >= 0
seen = np.zeros((n, 3), bool)
faces = []
for a0 in range(n):
    for s0 in range(3):
        if not on[a0, s0] or seen[a0, s0]:
            continue
        walk = []
        a, s = a0, s0
        while not seen[a, s]:
            seen[a, s] = True
            b, r = int(peers[a, s]), int(back[a, s])
            walk.append((a, b))
            for k in (1, 2, 3):
                t = (r + k) % 3
                if on[b, t]:
                    a, s = b, t
                    break
        faces.append(walk)
rows, cols, vals = [], [], []
twice, nonsimple, lengths, owners_len = 0, 0, [], []
for f, walk in enumerate(faces):
    net = {}
    for a, b in walk:
        net[key(a, b)] = net.get(key(a, b), 0) + (1 if a < b else -1)
    owners = [a for a, _ in walk]
    if len(set(owners)) != len(owners):
        nonsimple += 1
    for kk, v in net.items():
        if v == 0:
            twice += 1
            continue
        assert v in (1, -1)
        rows.append(seam_id[kk]); cols.append(f); vals.append(v)
    lengths.append(sum(1 for v in net.values() if v))
    owners_len.append(len(walk))
Cw = sp.csr_matrix((vals, (rows, cols)), shape=(len(ends), len(faces)), dtype=float)
OUT["registered_enrollment"]["walk_chart"] = {
    "faces": len(faces), "seams_walked_twice_by_one_face": twice, "faces_whose_walk_repeats_an_owner": nonsimple,
    "longest_boundary_of_a_face_in_seams": int(max(lengths)), "longest_walk_of_a_face_in_owners": int(max(owners_len)),
    "faces_with_no_boundary": int(sum(1 for L in lengths if L == 0)), "faces_with_a_boundary_of_more_than_36_seams": int(sum(1 for L in lengths if L > 36)),
    "greatest_curl_eigenvalue": sig(greatest(Cw), 8), "the_step_of_one_third_is_stable_below": 36}

# The simple-face chart: the faces whose walk passes no owner twice. A walk of two owners is one seam walked
# both ways: it has no boundary, takes no part in a face step and is no face for the registered constructor.
simple = [f for f, w in enumerate(faces) if len({a for a, _ in w}) == len(w)]
Cs = Cw[:, simple]
lab_s, sizes_s = clusters(Cs)
lam_s = greatest(Cs)
assert lam_s < 36
stations = d["stations"]
m = len(stations)
own_seams = [[seam_id[key(a, int(b))] for b in peers[a] if b >= 0] for a in stations]
faces_at = {}
for k, f in enumerate(simple):
    for a, _ in faces[f]:
        faces_at.setdefault(a, set()).add(k)
E0 = np.zeros((len(ends), m))
for i, a in enumerate(stations):
    for k in faces_at.get(a, ()):
        E0[:, i] += 3 * Cs[:, k].toarray().ravel()
watch = sorted({s for ss in own_seams for s in ss})
pos = {s: k for k, s in enumerate(watch)}
rec = float_run(Cs, E0, 1 / 3, 1, WINDOW, watch)
T = {}
for i in range(m):
    for j in range(m):
        if i == j:
            continue
        ser = rec[:, [pos[s] for s in own_seams[j]], i].T
        ch = ser - ser[:, :1]
        if np.any(np.abs(ch) > 1e-12):
            for k_, v in readers(ch).items():
                T.setdefault(k_, np.full((m, m), np.nan))[i, j] = v
P = T["peak16"]
ok = np.isfinite(P) & ~np.eye(m, dtype=bool)
ch200 = d["chains"]["200"]
rng200 = np.array(ch200["range"]).reshape(m, m)
x, y = np.array(ch200["x"]), np.array(ch200["y"])
iu = np.triu_indices(m, 1)
theta = np.arctan2(y[iu[1]] - y[iu[0]], x[iu[1]] - x[iu[0]])
fits = {RULES[k_]: fit_harmonics(rng200[iu], (v + v.T)[iu], theta) for k_, v in T.items() if k_ in ("peak16", "floor1000", "halfrise16")}
proper = [k for k, f in enumerate(simple) if len(faces[f]) >= 3]
above = T["floor1000"][0, 1:]
OUT["registered_enrollment"]["simple_face_chart"] = {
    "faces": len(simple), "of_them_one_seam_walked_both_ways_with_no_boundary": len(simple) - len(proper), "simple_cycles_of_three_or_more_owners": len(proper),
    "longest_boundary_of_a_face_in_seams": int(max(lengths[f] for f in simple)), "greatest_curl_eigenvalue": sig(lam_s, 8), "the_step_of_one_third_is_stable_below": 36,
    "clusters_of_faces_that_share_a_seam": int(len(sizes_s)), "largest_cluster": int(sizes_s.max()),
    "against_the_registered_electric_py": exact_check(Cs[:, proper], [faces[simple[k]] for k in proper], [False] * len(proper), E0[:, 0], ends, 12),
    "stations_that_launch": int(sum(1 for a in stations if faces_at.get(a))), "faces_launched_by_A": len(faces_at.get(stations[0], ())),
    "reflectors_of_A_that_read_a_change": int(np.isfinite(T["rawpeak"][0]).sum()),
    "first_reading_of_at_least_one_thousandth_e_in_the_row_of_A_least_and_greatest_record": [int(np.nanmin(above)), int(np.nanmax(above))],
    "reflectors_of_A_with_a_reading_of_at_least_one_thousandth_e": int(np.isfinite(above).sum()),
    "one_way_envelope_peaks_resolved": int(ok.sum()), "one_way_envelope_peaks_in_the_last_quarter_of_the_window": int((P[ok] > 120).sum()),
    "one_way_envelope_peak_in_the_row_of_A_in_records": [sig(v, 5) for v in P[0, 1:]],
    "first_receipt_ranges_in_the_row_of_A": [int(v) for v in np.array(d["first"]).reshape(m, m)[0, 1:]],
    "two_way_time_against_the_chain_range_at_T_200_all_pairs": fits}


def compact(value, indent=""):
    """Objects indented by one space; a list of numbers and strings, or a small object of such values, on one line."""
    plain = lambda v: v is None or not isinstance(v, (dict, list))
    flat_list = lambda v: isinstance(v, list) and all(plain(x) for x in v)
    one_line = json.dumps(value, separators=(",", ":"))
    if plain(value) or flat_list(value) or (isinstance(value, dict) and all(plain(x) or flat_list(x) for x in value.values()) and len(one_line) <= 150):
        return one_line
    inner = indent + " "
    if isinstance(value, list):
        return "[\n" + ",\n".join(inner + compact(v, inner) for v in value) + "\n" + indent + "]"
    return "{\n" + ",\n".join(inner + json.dumps(k) + ": " + compact(v, inner) for k, v in value.items()) + "\n" + indent + "}"


(HERE / "independent-check.json").write_text(compact(OUT) + "\n")
print(compact({k: v for k, v in OUT.items() if k in ("every_gateway_enrolled", "registered_enrollment")}))
