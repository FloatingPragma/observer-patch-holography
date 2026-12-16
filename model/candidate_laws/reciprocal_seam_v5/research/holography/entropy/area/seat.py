"""Conditional booked angles, exposures and fixed-volume comparison on five v5 seats."""

import argparse
import cmath
import json
from itertools import combinations
from math import atan2, cos, log, pi, sin, sqrt
from pathlib import Path

import numpy as np

from model.candidate_laws.reciprocal_seam_v5 import detector

from .. import boundary, records

HERE = Path(__file__).resolve().parent
C = 1 / sqrt(5)
SCALE = (3 + sqrt(3)) / 25
OMEGA = (5 - sqrt(5)) * pi / 12
TOL = 2e-12


def check(ok, why):
    if not ok:
        raise ValueError(why)


def close(x, y):
    check(np.allclose(x, y, rtol=0, atol=TOL), "inconsistent calibrated response")


def identity_branches(y, d, z):
    """Success environment indexed by all retained and unread records, omitting X's own code."""
    witness = None
    for x in range(1, 6):
        arms = {}
        for h, _ in boundary.terms(y, d):
            for u, _ in boundary.terms(h.left, z):
                for t, _ in boundary.terms(u.left, x):
                    if t.right != x:
                        continue
                    check(t.left == u.left and t.flux == 0, "changed success arm")
                    env = (
                        h.right,
                        u.right,
                        t.left,
                        h.collar,
                        u.collar,
                        t.collar,
                        h.flux,
                        u.flux,
                        t.flux,
                    )
                    check(
                        env not in arms,
                        "indistinguishable branches need amplitude addition",
                    )
                    arms[env] = h.amplitude * u.amplitude * t.amplitude
        if witness is None:
            witness = arms
        check(arms == witness, "label-dependent success coefficient")
    return sum(abs(amp) ** 2 for amp in witness.values())


def chart(owners, x, b):
    tab = detector.table()

    def framed(i, j):
        q = owners[i]
        ports = q["ports.u8"]
        slot = q["neighbors.u32"].index(j)
        return int(tab["frame"][(*sorted(ports), ports[slot])]), ports[slot]

    u, outgoing = framed(x, b)
    v, incoming = framed(b, x)
    check(u < 60 and v < 60, "unpointed frame")
    i, j = (v, u) if x < b else (u, v)
    action = 2 * int(tab["product"][tab["inverse"][i], j]) + int(x > b)
    check(tab["permutation"][action, outgoing] == incoming, "incompatible chart")
    return action, incoming


def clock(code, trial):
    """Quadrature means of the registered two-arm hand. Units are booked exposures."""
    stage = 12 * int(detector.table()["length"][code])
    offset = 0 if not trial else 2 if trial > 24 else 1 if trial % 2 else 11
    times = (12 + offset + stage, 12 + offset + 2 * stage)
    signal = np.array([cmath.exp(1j * OMEGA * t) for t in times])
    means = 1 / 6 + np.stack([signal.real, signal.imag], axis=1) / (4 * sqrt(3))
    return times, means


def arrows(code):
    """Signed three-blade means on corrected, original-reference appointments."""
    probs = detector.table()["code"][code, :, :, :].copy()
    # The two flux-changing coordinates have no surviving interference.
    probs[:, 22:, :] = 0.5
    diff = probs[1:25:2, :, 1] - probs[2:25:2, :, 1]
    return diff[:, [13, 7, 5]] * np.array([1, -1, 1])


def unit(rows):
    return rows / np.linalg.norm(rows, axis=1, keepdims=True)


def facets(normals):
    """Find hull faces solely by the side test, with outward orientation."""
    triangles = []
    for i, j, k in combinations(range(len(normals)), 3):
        a, b, c = normals[[i, j, k]]
        n = np.cross(b - a, c - a)
        if np.dot(a, n) < 0:
            n = -n
            j, k = k, j
        if np.all((normals - a) @ n < 1e-10):
            triangles.append((i, j, k))
    check(len(triangles) == 20, "not a triangulated 12-vertex boundary")
    return np.array(triangles)


def geometry(v, triangles):
    """Closed boundary, signed volume and independent gradients for all 36 components."""
    grad_area, grad_volume = np.zeros_like(v), np.zeros_like(v)
    a, b, c = (v[triangles[:, i]] for i in range(3))
    cross = np.cross(b - a, c - a)
    area = np.linalg.norm(cross, axis=1).sum() / 2
    volume = np.einsum("ij,ij->", a, np.cross(b, c)) / 6
    for k in range(3):
        j, i = triangles[:, (k + 1) % 3], triangles[:, (k + 2) % 3]
        np.add.at(grad_area, triangles[:, k], np.cross(v[j] - v[i], unit(cross)) / 2)
        np.add.at(grad_volume, triangles[:, k], np.cross(v[j], v[i]) / 6)
    return area, volume, grad_area, grad_volume


def local_cell(normals, ranges):
    """Euclidean tetrahedron from the origin and three measured rays at chosen ranges."""
    vertices = normals * np.array(ranges)[:, None]
    sides = np.cross(vertices, np.roll(vertices, -1, axis=0))
    twice_area = np.linalg.norm(sides, axis=1).sum() + np.linalg.norm(sides.sum(axis=0))
    volume = abs(np.linalg.det(vertices)) / 6
    prod = np.prod(ranges)
    close(volume, sqrt(2 * (1 - C) / 5) * prod / 6)
    bound = (3 * sqrt(1 - C**2) + sqrt(3) * (1 + C)) * prod ** (2 / 3)
    check(twice_area + TOL >= bound, "tetrahedron bound")
    return float(twice_area / bound), float(volume)


def challenge(vectors, ports, seat):
    # Use measured differences only. One unknown common attenuation cancels.
    normals = unit(vectors)
    gram = normals @ normals.T
    close(np.linalg.norm(vectors, axis=1), np.full(12, np.linalg.norm(vectors[0])))
    close(normals.T @ normals, 4 * np.eye(3))
    for row in gram:
        close(sorted(row), [-1] + [-C] * 5 + [C] * 5 + [1])
    local = gram[np.ix_(ports, ports)]
    det = float(np.linalg.det(local))
    if det < 1e-8:
        check(np.linalg.matrix_rank(local, tol=1e-9) == 2, "wrong angular rank")
        keep = [p for p in ports if gram[p, seat] > -1 + 1e-10]
        close(np.linalg.det(gram[np.ix_([*keep, 4], [*keep, 4])]), (2 / 5) * (1 + C))
        extra = 4
        omega = None
        lift = None
    else:
        close(local, (1 + C) * np.eye(3) - C)
        close(det, (2 / 5) * (1 - C))
        omega = 2 * atan2(sqrt(det), 1 + np.triu(local, 1).sum())
        close(omega, 7 * pi / 5)
        extra = None
        local_rays = normals[ports]
        minimum, vol0 = local_cell(local_rays, [1, 1, 1])
        close(minimum, 1)
        lift, vol1 = local_cell(local_rays, [1.2, 1 / 1.2, 1])
        close(vol0, vol1)
        check(lift > 1, "insensitive local radial control")
    tri = facets(normals)
    area, vol, da, dv = geometry(normals, tri)
    close(da, normals * area / 6)
    close(dv, normals * vol / 4)
    close(3 * vol * da, 2 * area * dv)
    # Unit-volume shape factor, computed without observing admission probability.
    raw_area, raw_vol, _, _ = geometry(vectors, tri)
    shape = raw_area / raw_vol ** (2 / 3)
    close(shape, area / vol ** (2 / 3))
    # A determinant-one deformation can be seen after recalibrating direction norms.
    skew = normals @ np.diag([1.2, 1 / 1.2, 1])
    changed, vol2, _, _ = geometry(skew, tri)
    close(vol2, vol)
    check(changed > area, "insensitive geometric control")
    return {
        "rank": 3 if omega else 2,
        "ports": ports,
        "extra_probe": extra,
        "steradians": None if omega is None else round(omega, 11),
        "shape": round(float(shape), 11),
        "local_radial_control_area_ratio": None if lift is None else round(lift, 11),
        "volume_preserving_shear_area_ratio": round(float(changed / area), 11),
    }


def check_chart(owners, route):
    x, b = route[:2]
    archived = boundary.route(owners, route)
    code, seat = chart(owners, x, b)
    r = owners[x]["rows.u8"]
    if archived["grant"]:
        check(r[24] == code and r[26] == seat, "archived chart")
        seed = records.manifest()["seed"]

        def draw(s):
            return (
                int(detector.random_words(seed, np.array([x]), s)[0]) >> 11
            ) * 2.0**-53

        times, means = clock(code, r[29])
        bits = sum(int(draw(34 + i) < q) << i for i, q in enumerate(means.flatten()))
        check(bits == r[33], "archived hand")
        for arm in range(2):
            conditional = (
                0.5
                if r[30] >= 22
                else detector.table()["code"][code, r[29], r[30], arm]
            )
            check(int(draw(50 + arm) < conditional) == r[31 + arm], "archived blade")
        check(times == (r[40] + 256 * r[41], r[42] + 256 * r[43]), "archived exposures")
    _, _, left, _, right = archived["labels"]
    for stock in range(7):
        close(
            identity_branches(left, right, stock), 1.0 if stock in range(1, 6) else 0.75
        )
    rows = arrows(code)
    close(np.linalg.norm(rows, axis=1), np.full(12, SCALE))
    ports = owners[b]["ports.u8"]
    results = challenge(rows, ports, seat)
    stages = set()
    for trial in range(157):
        times, q = clock(code, trial)
        stages.add(times[1] - times[0])
        raw = 4 * sqrt(3) * ((q[:, 0] - 1 / 6) + 1j * (q[:, 1] - 1 / 6))
        close(raw[1] * raw[0].conjugate(), cmath.exp(84j * OMEGA))
    check(stages == {84}, "unexpected arm separation")
    # Native positive control. Compare the corrected +pulse arm with raw idle.
    _, q0 = clock(code, 0)
    _, q1 = clock(code, 1)
    delta = 4 * sqrt(3) * np.linalg.norm(q1[1] - q0[1])
    close(delta, 2 * sin(OMEGA / 2))
    for setting in boundary.mixtures().values():
        # Simulate the raw signed mean with zero contribution from an erasure.
        # The inference below has no access to that probability.
        weighted = rows * float(setting["A"])
        check(challenge(weighted, ports, seat) == results, "spurious shape effect")
    return {
        "X": x,
        "B": b,
        "chart": code,
        "incoming": seat,
        "archived_grant": archived["grant"],
        "exposures": list(clock(code, r[29])[0]) if archived["grant"] else None,
        "recorded_hand_bits": r[33] if archived["grant"] else None,
        "arm_separation": 84,
        "unit_control_chord": round(float(delta), 11),
        **results,
    }


def static(k):
    """Independent constant-curvature reader. Match the proper volume to flat radius one."""
    if not k:
        return {
            "curvature": 0,
            "radius": 1,
            "area_ratio": 1,
            "radar_time_ratio": 1,
            "negative_delay_to_area_log_slope": round(7 / 6, 11),
        }
    check(0 < k < 1, "static patch")
    h = sqrt(k)

    def volume(r):
        return (r / 2 - sin(2 * h * r) / (4 * h)) / k

    lo, hi = 0, pi / (2 * h)
    check(volume(hi) > 1 / 3, "volume exceeds static cap")
    for _ in range(80):
        mid = (lo + hi) / 2
        if volume(mid) < 1 / 3:
            lo = mid
        else:
            hi = mid
    r = (lo + hi) / 2
    close(volume(r), 1 / 3)
    area = (sin(h * r) / h) ** 2
    delay = log((1 + sin(h * r)) / cos(h * r)) / h
    check(area < 1 and delay > r > 1, "incorrect static sign")
    u = h * r
    g = sin(u) ** 2 / (3 * (u - sin(u) * cos(u)) / 2)
    slope = (1 / (h * delay * cos(u)) - g) / (2 * (g - cos(u) / sin(u)))
    check(slope > 0, "non-monotone return")
    return {
        "curvature": k,
        "negative_delay_to_area_log_slope": round(slope, 11),
        "radius": round(r, 11),
        "area_ratio": round(area, 11),
        "radar_time_ratio": round(delay, 11),
    }


def result():
    owners = records.read()
    routes = [check_chart(owners, route) for route in records.ROUTES]
    return {
        "manifest_sha256": records.PIN,
        "angles_and_hand": routes,
        "static_controls": [static(x) for x in (0, 0.003, 0.03)],
        "numerical_absolute_tolerance": TOL,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    evidence = json.dumps(result(), indent=2, allow_nan=False) + "\n"
    out = HERE / "evidence.json"
    if args.write:
        out.write_text(evidence)
    else:
        check(out.read_text() == evidence, "stale receipt")
    print("Five screened comparisons and fixed-volume controls passed.")
