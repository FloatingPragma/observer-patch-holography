"""Second method for the deciding numbers of race.mjs.

From the RER root, after race.mjs (NumPy and SciPy):

    python3 -B model/candidate_laws/reciprocal_seam/openwave/experiments/signal_race/second_method.py [--collider PATH]

PATH is the collider checkout (default: the folder large-defect-collider beside the RER checkout). The
method shares no code with race.mjs and none with the collider:

  wiring      the icosahedron of the collider's sphere-frame.js (data), subdivided here, gateways from shared
              triangle edges; checked against the archived Level 4 run of the law (neighbors, reverse)
  enrollment  the offer hash written out here; checked against the offer bits of the archived Level 4 run
  J           breadth-first distances; checked against the first receipts of the archived Level 4 journals
  chain range sparse powers of the read operator on the whole sphere, no rim
  faces       a ring is the set of darts that start at one corner of the triangulation; the walk chart is
              the orbit rule of race.mjs written out here
  F           sparse matrices B -= h C E, E += h C^T B, an own narrowband reader, and the first nonzero
              reading as a distance between rings (no field at all)
  theory      phase and group speed of the regular lattice of rings at the carrier, and the planted anisotropy

It uses the same launch, chart rules, carrier and reader definitions as race.mjs: it confirms the arithmetic
and not the declarations. Data taken from race.json: the station draw and the numbers that are compared.
Writes second-method.json beside this file.
"""
import argparse
import hashlib
import json
import os
import re
from pathlib import Path

import numpy as np
import scipy.sparse as sp
from scipy.sparse.csgraph import connected_components, shortest_path
from scipy.sparse.linalg import eigsh

HERE = Path(__file__).resolve().parent
RER = Path(os.environ.get("RER_ROOT") or Path(__file__).resolve().parents[6])
parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
parser.add_argument("--collider", type=Path, default=RER.parent / "large-defect-collider", help="checkout of the Large Defect Collider")
COLLIDER = parser.parse_args().collider
FRAME = COLLIDER / "docs/LSS/sphere-frame.js"
ARCHIVE = RER / "model/candidate_laws/reciprocal_seam/runs/level4-seed2026120113.npz"
ARCHIVE_SHA256 = "bcb6e3a640ca2d4214c754f6d02720a0b0754006203deb0b2831d1982c1e9593"
MANIFEST = RER / "model/candidate_laws/reciprocal_seam/runs/manifest.json"
MANIFEST_SHA256 = "dd98ef3fee08a642666aa16e93f2113458f986dc3bd88e3c99f010314e80107a"
RELEASE = "20261203-electric-seams-v1"
SEED = 2026120113
LEVEL, WINDOW, PERIOD, SIGMA = 6, 160, 16, 8
OMEGA = 2 * np.pi / PERIOD
digest = lambda path: hashlib.sha256(Path(path).read_bytes()).hexdigest()
sig = lambda x, digits=8: float(f"{float(x):.{digits}g}")

# ------------------------------------------------------------------ wiring from the geometry
frame = json.loads(re.search(r"=\s*(\{.*\})\s*;?\s*$", FRAME.read_text(), re.S).group(1))
ROOT_V, ROOT_F = np.array(frame["vertices"]), np.array(frame["faces"])


def triangles(level):
    """Corner positions of every cell, keyed as the native address: parent * 4 + child."""
    tri = ROOT_V[ROOT_F]
    unit = lambda v: v / np.linalg.norm(v, axis=-1, keepdims=True)
    for _ in range(level):
        a, b, c = tri[:, 0], tri[:, 1], tri[:, 2]
        ab, bc, ca = unit(a + b), unit(b + c), unit(c + a)
        tri = np.stack([np.stack(x, axis=1) for x in ([a, ab, ca], [b, bc, ab], [c, ca, bc], [ab, bc, ca])], axis=1).reshape(-1, 3, 3)
    return tri


def wiring(level):
    tri = triangles(level)
    n = len(tri)
    _, corner = np.unique(np.round(tri.reshape(-1, 3) * 2 ** 36).astype(np.int64), axis=0, return_inverse=True)
    corner = corner.reshape(n, 3)
    # Slot s is the edge from corner s to corner s + 1. Two cells share an edge with opposite directions.
    start, end = corner, np.roll(corner, -1, axis=1)
    count = corner.max() + 1
    key, mirror = (start * count + end).ravel(), (end * count + start).ravel()
    order = np.argsort(key)
    position = order[np.searchsorted(key[order], mirror)]
    assert np.array_equal(key[position], mirror)
    return corner, (position // 3).reshape(n, 3), (position % 3).reshape(n, 3)


M64 = (1 << 64) - 1


def mix(x):
    x = ((x ^ (x >> 30)) * 0xBF58476D1CE4E5B9) & M64
    x = ((x ^ (x >> 27)) * 0x94D049BB133111EB) & M64
    return x ^ (x >> 31)


OFFER_STREAMS = [mix((stream + 0xD1B54A32D192ED03) & M64) for stream in (2, 3, 4)]


def offers(key):
    owner = mix((key + 0x9E3779B97F4A7C15) & M64)
    return sum(1 << slot for slot in range(3) if mix(SEED ^ owner ^ OFFER_STREAMS[slot]) & 15)


def enrolled(across, back, complete):
    n = len(across)
    if complete:
        return np.ones((n, 3), bool)
    mask = np.array([offers(key) for key in range(n)])
    mine = (mask[:, None] >> np.arange(3)) & 1
    theirs = (mask[across] >> back) & 1
    return (mine & theirs).astype(bool)


out = {"schema": "reciprocal_seam.signal_race.second_method.v1", "release": RELEASE, "seed": str(SEED),
       "inputs_sha256": {"sphere-frame.js": digest(FRAME), "level4-seed2026120113.npz": digest(ARCHIVE),
                         "runs/manifest.json": digest(MANIFEST), "race.json": digest(HERE / "race.json")}, "checks": {}}
assert out["inputs_sha256"]["level4-seed2026120113.npz"] == ARCHIVE_SHA256
assert out["inputs_sha256"]["runs/manifest.json"] == MANIFEST_SHA256

# ------------------------------------------------------------------ Level 4 against the archived run
with np.load(ARCHIVE, allow_pickle=False) as archive:
    a_neighbors, a_reverse, a_rows, a_first = (archive[k] for k in ("neighbors", "reverse", "primary_rows", "first_receipts"))
corner4, across4, back4 = wiring(4)
on4 = enrolled(across4, back4, False)
mask4 = np.array([offers(key) for key in range(len(across4))])
adjacency = lambda across, on: sp.csr_matrix((np.ones(on.sum()), (np.nonzero(on)[0], across[on])), shape=(len(across),) * 2)
dist4 = shortest_path(adjacency(across4, on4), unweighted=True)
same = np.isfinite(dist4)
# The archive packs a first receipt as version * 16 + value * 4 + supplier slot, 65535 where none arrives.
version4, supplier4 = a_first >> 4, a_first & 3
# The supplier of an origin: the lowest enrolled slot whose peer holds it one version earlier (channel M's route).
lowest = np.full(a_first.shape, 3)
for slot in (2, 1, 0):
    nearer = on4[:, slot][:, None] & (dist4[across4[:, slot]] == dist4 - 1)
    lowest[nearer] = slot
remote = same & (dist4 > 0)
out["checks"]["level_4_against_the_archived_run"] = {
    "owners": int(len(across4)),
    "gateways_equal_to_the_archive": bool(np.array_equal(across4, a_neighbors)),
    "peer_slots_equal_to_the_archive": bool(np.array_equal(back4, a_reverse)),
    "offer_bits_equal_to_the_archive": bool(np.array_equal(mask4, a_rows[:, 7])),
    "ordered_pairs_of_one_component": int(same.sum()),
    "a_first_receipt_is_archived_exactly_for_the_pairs_of_one_component": bool(np.array_equal(a_first != 65535, same)),
    "first_receipts_of_the_archived_journals_equal_to_the_gateway_distance": bool(np.array_equal(dist4[same].astype(int), version4[same].astype(int))),
    "suppliers_of_the_archived_journals_equal_to_the_lowest_slot_towards_the_origin": bool(np.array_equal(lowest[remote], supplier4[remote])),
}
assert all(v is True or isinstance(v, int) for v in out["checks"]["level_4_against_the_archived_run"].values())

# ------------------------------------------------------------------ Level 6
race = json.loads((HERE / "race.json").read_text())
corner, across, back = wiring(LEVEL)
N = len(across)


def seams_of(on):
    owner, slot = np.nonzero(on)
    peer = across[owner, slot]
    keep = owner < peer
    seam = -np.ones((N, 3), int)
    seam[owner[keep], slot[keep]] = np.arange(keep.sum())
    seam[peer[keep], back[owner[keep], slot[keep]]] = np.arange(keep.sum())
    return seam, int(keep.sum())


def ring_chart(on, seam, count):
    """Ring chart: the darts that start at one corner form a ring. A ring is a face when all are enrolled."""
    corners = corner.max() + 1
    intact = np.ones(corners, bool)
    np.logical_and.at(intact, corner.ravel(), on.ravel())
    face = -np.ones(corners, int)
    face[intact] = np.arange(intact.sum())
    owner, slot = np.nonzero(on & intact[corner])
    sign = np.where(owner < across[owner, slot], 1.0, -1.0)
    C = sp.csr_matrix((sign, (face[corner[owner, slot]], seam[owner, slot])), shape=(int(intact.sum()), count))
    face_of_dart = np.where(on & intact[corner], face[corner], -1)
    return C, face_of_dart


def walk_chart(on, seam, count):
    """Walk chart: orbits of 'arrive at slot r, leave through the next enrolled slot after r'."""
    nxt = -np.ones(3 * N, int)
    for a, s in zip(*np.nonzero(on)):
        b, r = across[a, s], back[a, s]
        for k in (1, 2, 3):
            t = (r + k) % 3
            if on[b, t]:
                nxt[3 * a + s] = 3 * b + t
                break
    face_of_dart = -np.ones(3 * N, int)
    faces = 0
    for dart in np.nonzero(on.ravel())[0]:
        if face_of_dart[dart] >= 0:
            continue
        while face_of_dart[dart] < 0:
            face_of_dart[dart] = faces
            dart = nxt[dart]
        faces += 1
    owner, slot = np.nonzero(on)
    sign = np.where(owner < across[owner, slot], 1.0, -1.0)
    C = sp.csr_matrix((sign, (face_of_dart[3 * owner + slot], seam[owner, slot])), shape=(faces, count))  # duplicates add: +1 - 1 = 0
    C.eliminate_zeros()
    return C, face_of_dart.reshape(N, 3)


def faces_through(C, face_of_dart, on, owner):
    found = []
    for s in range(3):
        f = face_of_dart[owner, s]
        if on[owner, s] and f >= 0 and C.indptr[f + 1] > C.indptr[f] and f not in found:
            found.append(f)
    return found


def narrowband(series):
    """series: (gateways, records). Returns the record of the greatest envelope, refined, and the phase delay."""
    n = np.arange(series.shape[1])
    gap = n[None, :] - n[:, None]
    kernel = np.where(np.abs(gap) <= int(np.ceil(5 * SIGMA)), np.exp(-gap ** 2 / (2 * SIGMA ** 2)), 0) * np.exp(-1j * OMEGA * n)[None, :]
    a = series @ kernel.T
    envelope = (np.abs(a) ** 2).sum(axis=0)
    peak = int(np.argmax(envelope))
    if not envelope[peak] > 0 or peak in (0, len(n) - 1):
        return np.nan, np.nan
    lo, mid, hi = np.log(envelope[peak - 1:peak + 2])
    group = peak + (lo - hi) / (2 * (lo - 2 * mid + hi))
    delay = -np.angle((a[:, peak] ** 2).sum()) / 2 / OMEGA
    half = np.pi / OMEGA
    return group, delay + half * np.round((group - delay) / half)


def field(C, face_of_dart, on, seam, stations, h, steps_per_record, launchers=None):
    """One-way envelope-peak and phase delays of every ordered pair, and the launch owner's own readings."""
    m = len(stations)
    launchers = range(m) if launchers is None else launchers
    E = np.zeros((C.shape[1], len(launchers)))
    for col, i in enumerate(launchers):
        for f in faces_through(C, face_of_dart, on, stations[i]):
            E[:, col] += C[f].toarray().ravel() * 3
    B = np.zeros((C.shape[0], len(launchers)))
    CT = C.T.tocsr()
    rows = [(j, s) for j in range(m) for s in range(3) if on[stations[j], s]]
    index = np.array([seam[stations[j], s] for j, s in rows])
    outward = np.array([1.0 if stations[j] < across[stations[j], s] else -1.0 for j, s in rows])
    record = np.zeros((WINDOW + 1, len(rows), len(launchers)))
    record[0] = outward[:, None] * E[index]
    for n in range(1, WINDOW + 1):
        for _ in range(steps_per_record):
            B -= h * (C @ E)
            E += h * (CT @ B)
        record[n] = outward[:, None] * E[index]
    group, phase = np.full((m, m), np.nan), np.full((m, m), np.nan)
    own = np.zeros((len(launchers), WINDOW + 1))
    for col, i in enumerate(launchers):
        for j in range(m):
            mine = [k for k, (jj, _) in enumerate(rows) if jj == j]
            series = record[:, mine, col].T
            if j == i:
                own[col] = np.abs(series).max(axis=0) if len(mine) else 0
                continue
            series = series - series[:, :1]
            if len(mine) and np.any(series != 0):
                group[i, j], phase[i, j] = narrowband(series)
    return group, phase, own


def chain_ranges(on, stations, versions):
    share = 1 / (1 + on.sum(axis=1))
    read = (sp.identity(N, format="csr") + adjacency(across, on)) @ sp.diags(share)
    X = np.zeros((N, len(stations)))
    X[stations, np.arange(len(stations))] = 1
    for _ in range(versions):
        X = read @ X
    L = np.log(X[stations] * share[stations][:, None]).T          # L[i, j] = ln k from station i to station j
    squared = np.diag(L)[:, None] + np.diag(L)[None, :] - L - L.T
    np.fill_diagonal(squared, 0)
    return np.sqrt(np.maximum(squared, 0))


def chart_of(ranges):
    m = len(ranges)
    centre = np.eye(m) - 1 / m
    values, vectors = np.linalg.eigh(-centre @ (ranges ** 2) @ centre / 2)
    top = np.argsort(values)[::-1][:2]
    return vectors[:, top] * np.sqrt(values[top])


def harmonic(bearings, values, order):
    return float(2 * abs(np.mean(values * np.exp(1j * order * bearings))))


def compare(ranges, xy, two_way):
    i, j = np.triu_indices(len(ranges), 1)
    keep = np.isfinite(two_way[i, j])
    i, j = i[keep], j[keep]
    x, y = ranges[i, j], two_way[i, j]
    slope, intercept = np.polyfit(x, y, 1)
    misfit = y / (intercept + slope * x) - 1
    bearing = np.arctan2(xy[j, 1] - xy[i, 1], xy[j, 0] - xy[i, 0])
    return {"pairs": int(len(x)), "records_per_unit_of_chain_range": sig(slope), "intercept_in_records": sig(intercept),
            "mean_misfit": sig(np.abs(misfit).mean(), 6), "harmonics_2_4_6_of_the_misfit": [sig(harmonic(bearing, misfit, k), 5) for k in (2, 4, 6)]}


def table(prep):
    rows = race["preparations"][prep]["table_of_all_pairs"]["rows"]
    m = len(race["preparations"][prep]["stations"])
    cols = {name: np.full((m, m), np.nan) for name in ("first", "r120", "r200", "J", "env", "phase", "front", "ij", "ji")}
    for i, j, first, r120, r200, _, J, _, env, phase, front, ij, ji in rows:
        for name, value in (("first", first), ("r120", r120), ("r200", r200), ("J", J), ("env", env), ("phase", phase), ("front", front)):
            cols[name][i, j] = cols[name][j, i] = np.nan if value is None else value
        cols["ij"][i, j], cols["ij"][j, i] = (np.nan if ij is None else ij), (np.nan if ji is None else ji)
    return cols


def ring_distance(C, sources):
    """Rings that share a seam are one step apart. Distance of every ring from a set of rings."""
    K = (abs(C) @ abs(C).T).tocsr()
    start = sp.csr_matrix((np.ones(len(sources)), (np.zeros(len(sources), int), sources)), shape=(1, C.shape[0]))
    full = sp.vstack([sp.hstack([sp.csr_matrix((1, 1)), start]), sp.hstack([start.T, K])]).tocsr()
    return shortest_path(full, unweighted=True, indices=0)[1:] - 1


def greatest(C):
    """Greatest eigenvalue of the curl, from a fixed start vector."""
    start = np.cos(1.7 * np.arange(C.shape[0]) + 0.3)
    return sig(eigsh((C @ C.T).asfptype(), k=1, which="LA", return_eigenvectors=False, tol=1e-10, v0=start)[0])


for prep, complete in (("every_gateway_enrolled", True), ("registered_enrollment", False)):
    theirs, cols = race["preparations"][prep], table(prep)
    stations = np.array(theirs["stations"])
    m = len(stations)
    on = enrolled(across, back, complete)
    seam, count = seams_of(on)
    result = {"enrolled_seams": count, "enrolled_seams_of_race_mjs": theirs["enrolled_seams"]}
    # Stations and channel J.
    dist = shortest_path(adjacency(across, on), unweighted=True, indices=stations)
    d = dist[:, stations]
    off = ~np.eye(m, dtype=bool)
    result["stations"] = {"within_gateways_of_A": int(d[0].max()), "least_gateways_apart": int(d[off].min()),
                          "first_receipt_ranges_equal_to_race_mjs": bool(np.array_equal(d[off], cols["first"][off]))}
    result["channel_J"] = {"two_way_times_equal_to_race_mjs": bool(np.array_equal((d + d.T)[off], cols["J"][off]))}
    # Chain ranges and the chain chart.
    charts = {}
    for T, name in ((120, "r120"), (200, "r200")):
        ranges = chain_ranges(on, stations, T)
        charts[T] = (ranges, chart_of(ranges))
        result["chain_range_T_%d" % T] = {"greatest_difference_from_race_mjs": sig(np.abs(ranges - cols[name])[off].max(), 3),
                                          "least_and_greatest_range": [sig(ranges[off].min(), 6), sig(ranges.max(), 6)]}
    ranges, xy = charts[200]
    result["channel_J"]["against_the_chain_range_T_200"] = compare(ranges, xy, d + d.T)
    # Face charts.
    Cr, dart_r = ring_chart(on, seam, count)
    Cw, dart_w = walk_chart(on, seam, count)
    labels_r = connected_components((abs(Cr) @ abs(Cr).T), directed=False)[1]
    sizes = np.bincount(labels_r)
    result["ring_chart"] = {"faces": int(Cr.shape[0]), "clusters": int(len(sizes)), "largest_cluster": int(sizes.max()),
                            "greatest_curl_eigenvalue": greatest(Cr)}
    result["walk_chart"] = {"faces": int(Cw.shape[0]), "greatest_curl_eigenvalue": greatest(Cw),
                            "faces_with_no_boundary": int((np.diff(Cw.indptr) == 0).sum())}
    if complete:
        # The ring chart at one step of 1/3 per record.
        group, phase, own = field(Cr, dart_r, on, seam, stations, 1 / 3, 1)
        env, ph = group + group.T, phase + phase.T
        result["channel_F_ring_chart_step_one_third"] = {
            "greatest_difference_of_a_two_way_envelope_peak_from_race_mjs_in_records": sig(np.nanmax(np.abs(env - cols["env"])[off]), 3),
            "greatest_difference_of_a_two_way_phase_delay_from_race_mjs_in_records": sig(np.nanmax(np.abs(ph - cols["phase"])[off]), 3),
            "envelope_peak_against_the_chain_range_T_200": compare(ranges, xy, env), "phase_delay_against_the_chain_range_T_200": compare(ranges, xy, ph),
            "two_way_time_per_two_way_time_of_J": [sig(np.nanmin((env / (d + d.T))[off]), 6), sig(np.nanmax((env / (d + d.T))[off]), 6)]}
        # The first nonzero reading with no field: an owner reads when the launch reaches one of its rings.
        front = np.zeros((m, m))
        for i in range(m):
            from_i = ring_distance(Cr, faces_through(Cr, dart_r, on, stations[i]))
            for j in range(m):
                front[i, j] = min(from_i[f] for f in faces_through(Cr, dart_r, on, stations[j]))
        two = front + front.T
        result["first_nonzero_reading_as_a_distance_between_rings"] = {
            "pairs_equal_to_the_whole_number_field_of_race_mjs": int((two[off] == cols["front"][off]).sum() // 2), "pairs": m * (m - 1) // 2,
            "against_the_chain_range_T_200": compare(ranges, xy, two),
            "two_way_time_per_two_way_time_of_J": [sig((two[off] / (d + d.T)[off]).min(), 6), sig((two[off] / (d + d.T)[off]).max(), 6)]}
    else:
        # The ring chart: which stations share a cluster of rings.
        rings = [faces_through(Cr, dart_r, on, a) for a in stations]
        # A station reads a face when one of its seams lies on it.
        reads = [set(labels_r[f] for s in range(3) if on[a, s] for f in Cr[:, seam[a, s]].nonzero()[0]) for a in stations]
        launch = [set(labels_r[f] for f in fs) for fs in rings]
        both = sum(1 for i in range(m) for j in range(i + 1, m) if launch[i] & reads[j] and launch[j] & reads[i])
        result["ring_chart"].update({"stations_with_a_ring": int(sum(1 for fs in rings if fs)), "rings_through_A": len(rings[0]),
            "cluster_sizes_of_the_rings_of_A": [int(sizes[labels_r[f]]) for f in rings[0]],
            "reflectors_with_a_seam_on_a_cluster_of_A": int(sum(1 for j in range(1, m) if launch[0] & reads[j])),
            "pairs_that_share_a_cluster_both_ways": int(both)})
        # The walk chart: one step of 1/3 from A, and two steps of 1/6 from every station.
        _, _, own = field(Cw, dart_w, on, seam, stations, 1 / 3, 1, launchers=[0])
        result["walk_chart"]["greatest_reading_of_A_on_its_own_seams_at_one_third_records_40_80_120_160_in_thirds"] = ["%.3e" % own[0][k] for k in (40, 80, 120, 160)]
        group, phase, own = field(Cw, dart_w, on, seam, stations, 1 / 6, 2)
        env = group + group.T
        ours, theirs_env = np.isfinite(env), np.isfinite(cols["env"])
        shared = ours & theirs_env & off
        result["channel_F_walk_chart_two_steps_of_one_sixth"] = {
            "pairs_with_a_resolved_peak_both_ways": int(ours[np.triu_indices(m, 1)].sum()), "the_same_pairs_as_race_mjs": bool(np.array_equal(ours & off, theirs_env & off)),
            "greatest_difference_of_a_two_way_envelope_peak_from_race_mjs_in_records": sig(np.abs(env - cols["env"])[shared].max(), 3),
            "envelope_peak_against_the_chain_range_T_200": compare(ranges, xy, env)}
    out["checks"][prep] = result

# ------------------------------------------------------------------ theory on the regular lattice of rings
A3 = np.array([[1, 0], [0.5, np.sqrt(3) / 2], [-0.5, np.sqrt(3) / 2]])   # ring to neighbouring ring, in ring spacings


def frequency(k, weights, h):
    lam = (weights * 4 * np.sin(k @ A3.T / 2) ** 2).sum(axis=-1)
    return 2 * np.arcsin(h * np.sqrt(lam) / 2)


def delays(weights, h, steps):
    """Phase and group delay per ring spacing along every bearing, at the carrier, in records."""
    angles = np.radians(np.arange(0, 360, 1.0))
    target = OMEGA / steps
    grid = np.radians(np.arange(0, 360, 0.02))
    radius = np.full(len(grid), 1.0)
    for _ in range(60):                                         # the curve of constant frequency, by Newton steps along the ray
        k = radius[:, None] * np.stack([np.cos(grid), np.sin(grid)], axis=1)
        w, dw = frequency(k, weights, h), (frequency(k * (1 + 1e-6), weights, h) - frequency(k * (1 - 1e-6), weights, h)) / (2e-6 * radius)
        radius -= (w - target) / dw
    k = radius[:, None] * np.stack([np.cos(grid), np.sin(grid)], axis=1)
    eps = 1e-6
    gradient = np.stack([(frequency(k + [eps, 0], weights, h) - frequency(k - [eps, 0], weights, h)) / (2 * eps),
                         (frequency(k + [0, eps], weights, h) - frequency(k - [0, eps], weights, h)) / (2 * eps)], axis=1) * steps
    ray = np.arctan2(gradient[:, 1], gradient[:, 0]) % (2 * np.pi)
    order = np.argsort(ray)
    group = np.interp(angles, ray[order], (1 / np.linalg.norm(gradient, axis=1))[order], period=2 * np.pi)
    # Phase delay along a ray: k . x / omega with k the wave vector whose ray points along x.
    unit = gradient / np.linalg.norm(gradient, axis=1, keepdims=True)
    phase = np.interp(angles, ray[order], ((k * unit).sum(axis=1) / OMEGA)[order], period=2 * np.pi)
    return angles, group, phase


plain = np.ones(3)
angles, group13, phase13 = delays(plain, 1 / 3, 1)
_, group16, phase16 = delays(plain, 1 / 6, 2)
unit = np.sqrt(200 / 8)                                         # ring spacings per unit of chain range at T = 200
planted = np.array([1.0, 1.0, 1.0])
planted[0] = 0.8
_, group_p, _ = delays(planted, 1 / 3, 1)
second = 2 * abs(np.mean((group_p / group_p.mean() - 1) * np.exp(2j * angles)))
read = race["preparations"]["every_gateway_enrolled"]
at_200 = lambda block: block["chain_length_200"]["table_of_all_pairs"]
read_peak = at_200(read["channel_F"]["ring_chart_step_one_third"]["envelope_peak_against_the_chain_range"])["records_per_unit_of_chain_range"]
read_phase = at_200(read["channel_F"]["ring_chart_step_one_third"]["phase_delay_against_the_chain_range"])["records_per_unit_of_chain_range"]
out["checks"]["theory_on_the_regular_lattice_of_rings"] = {
    "ring_spacings_per_unit_of_chain_range_at_T_200": sig(unit),
    "carrier_wavelength_in_ring_spacings": sig(PERIOD / phase13.mean(), 5),
    "step_one_third": {"group_speed_in_ring_spacings_per_record": sig(1 / group13.mean(), 6), "phase_speed": sig(1 / phase13.mean(), 6),
                       "sixth_harmonic_of_the_group_delay": sig(2 * abs(np.mean((group13 / group13.mean() - 1) * np.exp(6j * angles))), 4),
                       "two_way_records_per_unit_of_chain_range_by_group_delay": sig(2 * unit * group13.mean(), 6),
                       "two_way_records_per_unit_of_chain_range_by_phase_delay": sig(2 * unit * phase13.mean(), 6),
                       "read_by_race_mjs_envelope_peak": read_peak, "read_by_race_mjs_phase_delay": read_phase,
                       "envelope_peak_read_relative_to_the_group_delay": sig(read_peak / (2 * unit * group13.mean()) - 1, 3),
                       "phase_delay_read_relative_to_the_phase_delay_of_the_lattice": sig(read_phase / (2 * unit * phase13.mean()) - 1, 3)},
    "two_steps_of_one_sixth": {"group_speed_in_ring_spacings_per_record": sig(1 / group16.mean(), 6), "phase_speed": sig(1 / phase16.mean(), 6),
                               "group_delay_relative_to_step_one_third": sig(group16.mean() / group13.mean() - 1, 4)},
    "long_wave_limit_speed_in_ring_spacings_per_record": sig(np.sqrt(1.5) / 3, 6),
    "planted_anisotropy_weight_0.8": {"second_harmonic_of_the_group_delay_at_the_carrier": sig(second, 4),
        "second_harmonic_in_the_long_wave_limit": sig((1 / 1.3 - 1 / 1.5) / (1 / 1.3 + 1 / 1.5) / 2, 4),
        "read_by_race_mjs": at_200(read["controls"]["planted_anisotropy"]["envelope_peak_against_the_chain_range"])["harmonics_2_4_6_of_the_misfit"][0]},
}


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


(HERE / "second-method.json").write_text(compact(out) + "\n")
print(compact(out["checks"]))
