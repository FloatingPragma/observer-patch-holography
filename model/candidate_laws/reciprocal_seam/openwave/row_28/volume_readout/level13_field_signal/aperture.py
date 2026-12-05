"""Bound the available free electric chart at the actual Level 13 echo seam."""

import argparse
from collections import defaultdict, deque
from fractions import Fraction
from functools import cache
from hashlib import sha256
import json
from pathlib import Path
from struct import pack

import numpy as np

from .....cosmology.level13_observers.history.stream import ARCHIVE, EXPECTED, RELEASE, require


HERE = Path(__file__).resolve().parent
REPORT = HERE / "aperture.json"
RUN = "level13"
SEAM = (0, 67108864)
SELECTED_FACE = (0, 268435456, 201326592, 134217728, 67108864)
LAYOUTS = {
    "neighbors.u32": ("<u4", 3), "reverse.u8": ("u1", 3),
    "rows.u8": ("u1", 48), "electric.i8": ("i1", 8),
}
# A closed chart has at most 31 faces when the geometric dual-radius cap is 3.
DUAL_CAP = 3
ARCHIVE_FACE_SAFETY_CAP = 128


def sides(f):
    return zip(f, f[1:] + f[:1], strict=True)


def edge(a, b):
    return (a, b) if a < b else (b, a)


def source(archive):
    root = archive / RUN
    blob = (root / "manifest.json").read_bytes()
    require(sha256(blob).hexdigest() == EXPECTED[RUN], "Unregistered Level 13 manifest")
    man = json.loads(blob)
    require(man["release"] == RELEASE and man["run"] == RUN, "Unregistered release")
    geo = (root / "material" / "geometry.json").read_bytes()
    require(sha256(geo).hexdigest() == man["files"][f"{RUN}/material/geometry.json"]["sha256"],
            "Different registered geometry receipt")
    geom = json.loads(geo)
    count = geom["owners"]
    maps = {}
    for name, (dtype, cols) in LAYOUTS.items():
        path = root / "material" / name
        require(path.stat().st_size == man["files"][f"{RUN}/material/{name}"]["bytes"],
                f"Bad extent of {name}")
        maps[name] = np.memmap(path, dtype=dtype, mode="r", shape=(count, cols))
    touched = set()

    @cache
    def read(a):
        require(0 <= a < count, "Native address outside complete run")
        touched.add(a)
        return tuple(tuple(map(int, maps[name][a])) for name in LAYOUTS)

    def receipt():
        digest = sha256()
        for a in sorted(touched):
            digest.update(pack("<Q", a))
            for name in LAYOUTS:
                digest.update(maps[name][a].tobytes())
        return {"level13_manifest_sha256": EXPECTED[RUN], "geometry_sha256": sha256(geo).hexdigest(),
                "material_file_record_layouts": LAYOUTS, "named_rows_touched": len(touched),
                "sampled_rows_sha256": digest.hexdigest(), "whole_material_arrays_hashed": False}

    return read, receipt


def native_graph(read):
    @cache
    def link(a, s):
        peers, reverse, row, flux = read(a)
        b, t = peers[s], reverse[s]
        require(0 <= t < 3, "Unexpected reverse slot")
        bpeers, brev, brow, bflux = read(b)
        require(bpeers[t] == a and brev[t] == s, "Selected geometry is not reciprocal")
        offered = bool((row[7] >> s & 1) and (brow[7] >> t & 1))
        pair = flux[s], bflux[t]
        require((offered and -128 not in pair and sum(pair) == 0)
                or (not offered and pair == (-128, -128)),
                "Missing or inconsistent opposed signed archive readings")
        return b, t, offered, pair

    @cache
    def face(a, s):
        start = a, s
        walk = []
        for _ in range(6):
            walk.append(a)
            b, t, _, _ = link(a, s)
            a, s = b, (t + 1) % 3
            if (a, s) == start:
                require(len(walk) in (5, 6) and len(set(walk)) == len(walk),
                        "Unregistered face length or repetition")
                k = walk.index(min(walk))
                return tuple(walk[k:] + walk[:k])
        raise ValueError("Geometric face has not closed by its sixth side")

    @cache
    def edge_row(a, b):
        require(a < b, "Pass ordered endpoints")
        a_peers = read(a)[0]
        require(a_peers.count(b) == 1, "Not a unique native gateway")
        s = a_peers.index(b)
        _, t, enrolled, signs = link(a, s)
        return (s, t), enrolled, signs

    @cache
    def missing(f):
        return frozenset(e for a, b in sides(f) if not edge_row(*(e := edge(a, b)))[1])

    def adjacent(f):
        for a, b in sides(f):
            yield face(b, read(b)[0].index(a))

    return face, edge_row, missing, adjacent


def component(root, adjacent, accept, depth_cap=None):
    seen = {root: 0}
    todo = deque([root])
    while todo:
        f = todo.popleft()
        if seen[f] == depth_cap:
            continue
        for g in adjacent(f):
            if g not in seen and accept(g):
                seen[g] = seen[f] + 1
                todo.append(g)
                require(len(seen) <= ARCHIVE_FACE_SAFETY_CAP, "Bounded face survey hit size cap")
    return seen


def incidence(faces):
    rims = defaultdict(list)
    for i, f in enumerate(faces):
        for a, b in sides(f):
            rims[edge(a, b)].append((i, 1 if a < b else -1))
    mat = [[0] * len(faces) for _ in faces]
    boundary = set()
    for row in rims.values():
        require(len(row) <= 2 and (len(row) == 1 or sum(s for _, s in row) == 0),
                "Inconsistent oriented face map")
        if len(row) == 1:
            boundary.add(row[0][0])
        for i, a in row:
            for j, b in row:
                mat[i][j] += a * b
    reached = {0}
    todo = [0]
    for i in todo:
        for j, k in enumerate(mat[i]):
            if j == i or k == 0:
                continue
            require(k == -1, "Unexpected shared-face overlap")
            if j not in reached:
                reached.add(j)
                todo.append(j)
    require(len(reached) == len(faces) and boundary, "Open connected electric chart required")
    require(all(mat[i][i] == len(f) for i, f in enumerate(faces)), "Invalid face norm")
    return tuple(sorted(rims)), mat


def band(faces):
    _, k = incidence(faces)
    b = [[6 * (i == j) - x for j, x in enumerate(row)] for i, row in enumerate(k)]
    require(all(x >= 0 for row in b for x in row), "Perron bound requires nonnegative B")

    def advance(m, v):
        return [sum(x * y for x, y in zip(row, v, strict=True)) for row in m]

    v = [1] * len(faces)
    for _ in range(20):
        v = advance(b, v)
    power = max(v)
    ray = None if not power else Fraction(
        sum(x * y for x, y in zip(v, advance(k, v), strict=True)), sum(x * x for x in v))
    # Every connected chart has a private rim. Thus Cx = 0 forces one
    # coordinate to vanish and then all by sharing, so K is positive.
    return {"max_row_sum_of_B_to_20": power, "five_to_20": 5**20,
            "excludes_lambda_through_one": power < 5**20,
            "rayleigh_quotient": str(ray) if ray is not None else None,
            "rayleigh_display": float(ray) if ray is not None else None,
            "certifies_positive_lambda_below_one": ray is not None and 0 < ray < 1}


def chart(faces, edge_row):
    faces = [SELECTED_FACE, *sorted(set(faces) - {SELECTED_FACE})]
    edges, _ = incidence(faces)
    rows = [edge_row(a, b) for a, b in edges]
    return {"faces": faces, "edges": edges, "signed_archive_by_edge": [r[2] for r in rows],
            "enrolled_in_archive_by_edge": [r[1] for r in rows],
            "opposed_slot_indices_by_edge": [r[0] for r in rows],
            "incident_face_indices": [i for i, f in enumerate(faces)
                                      if any(edge(a, b) == SEAM for a, b in sides(f))],
            "selected_seam": SEAM, "band": band(faces)}


def report(archive=ARCHIVE):
    read, metadata = source(archive)
    face, edge_row, missing, adjacent = native_graph(read)
    a, b = SEAM
    sides_on_seam = (face(b, read(b)[0].index(a)), face(a, read(a)[0].index(b)))
    require(sides_on_seam[0] == SELECTED_FACE and not missing(SELECTED_FACE),
            "Expected enrolled pentagon at named seam")
    require(bool(missing(sides_on_seam[1])), "Expected the opposite face to lack enrollment")
    assembled = component(SELECTED_FACE, adjacent, lambda f: not missing(f))
    result = chart(assembled, edge_row)
    require(result["band"]["excludes_lambda_through_one"], "Unresolved archived low-mode check")

    nested = [component(SELECTED_FACE, adjacent, lambda f: True, r)
              for r in range(DUAL_CAP + 1)]
    rebook = chart(nested[-1], edge_row)
    require(rebook["band"]["certifies_positive_lambda_below_one"], "Unresolved positive control")
    result.update({"release": RELEASE, "archive_scope": "Saturated connected geometric face component on"
                   " mutually enrolled Level 13 seams incident to 0 / 67108864, not a global band.",
                   "seam_geometric_faces": [{"face": f, "unenrolled_edges": sorted(missing(f))}
                                            for f in sides_on_seam],
                   "archive_saturated_max_face_distance": max(assembled.values()),
                   "rebooked_control": {**rebook, "scope": "Prepare all links within radius-three geometric"
                       " chart. Unenrolled signed words are missing sentinels, not starting fields.",
                       "geometric_face_radius": DUAL_CAP,
                       "require_new_bookings": sorted(set.union(*(set(missing(f)) for f in nested[-1])))},
                   "source": metadata()})
    return result


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--archive", type=Path, default=ARCHIVE)
    p.add_argument("--verify", action="store_true")
    args = p.parse_args()
    data = json.dumps(report(args.archive), indent=2, sort_keys=True) + "\n"
    if args.verify:
        require(data == REPORT.read_text(), "Named chart receipt does not replay")
        print("Verified the archived Level 13 band obstruction and rebooked positive control")
    else:
        print(data, end="")


if __name__ == "__main__":
    main()
