"""Acquire closed-shell clocks and oriented sky bearings and certify the reconstruction."""

import argparse
from fractions import Fraction as Q
from hashlib import sha256
import json
import math
import os
from pathlib import Path
import sys

import numpy as np
from scipy.stats import beta

from certificate import around_distance, certify, face_area_total, square
from shell import (
    AXES,
    HERE,
    NATIVE_EDGES,
    NATIVE_FACES,
    anti_survey,
    law,
    measures,
    solve,
)

sys.path.insert(0, str(HERE.parent))
from run import LABELS, return_law  # noqa: E402

N_TIMES = 2**42
N_POLAR = 2**29
ALPHA_PER = 0.01 / 512
SEED = 26112926
USB = Path(
    os.getenv(
        "MV_ARCHIVE",
        "/Volumes/My Passport/OPH Universes/mamenas-visser-formation-20261129",
    )
)


def file_digest(path):
    return sha256(path.read_bytes()).hexdigest()


def pure(v):
    return np.outer(v, v.conj())


def timings(rng, p):
    # All failures kept. The sum of n independent two-mark waits is one
    # negative binomial with 2n successes, at clock-versus-mark rate.
    r = 2 * N_TIMES
    hits = int(rng.negative_binomial(r, p / (0.5 + p)))
    lo = beta.ppf(ALPHA_PER / 2, r, hits + 1)
    hi = beta.ppf(1 - ALPHA_PER / 2, r, hits)
    estimated = hits / r
    return dict(
        returns=N_TIMES,
        total_ticks=hits,
        mean=estimated,
        interval=[(1 - hi) / hi, (1 - lo) / lo],
    )


def native_reference_rates():
    q = {}
    for i, j in NATIVE_EDGES:
        a = pure(np.r_[np.zeros(3), AXES[i]])
        b = pure(np.r_[np.zeros(3), AXES[j]])
        initial = (1 - law.probability(a, b)) / 2
        for word in (0, math.sqrt(2), 0, math.sqrt(2)):
            op = law.seam_kraus((i, j), word)
            a = law.channel(op, a)
            b = law.channel(op, b)
            assert abs((1 - law.probability(a, b)) / 2 - initial) < 1e-13
        assert abs(initial - 0.4) < 1e-14
        q[(i, j)] = initial
    return q


def native_loaded_rates():
    rates = {}
    for e in NATIVE_EDGES:
        table = [return_law(e, labels, h=h) for labels in LABELS for h in range(5)]
        p = 0.5 if min(e) < 2 else 0.4
        assert max(abs(z - p) for z in table) < 1e-14
        rates[e] = p
    return rates


def subdivide(vertices, faces):
    pts = list(vertices)
    mids = {}

    def midpoint(a, b):
        e = tuple(sorted((a, b)))
        if e not in mids:
            mids[e] = len(pts)
            pts.append((vertices[a] + vertices[b]) / 2)
        return mids[e]

    trilist = []
    for a, b, c in faces:
        ab, bc, ca = midpoint(a, b), midpoint(b, c), midpoint(c, a)
        trilist.extend([(a, ab, ca), (b, bc, ab), (c, ca, bc), (ab, bc, ca)])
    return np.array(pts), trilist


def subdivision_data(vertices, faces):
    rows = []
    for level in range(4):
        center = vertices.mean(axis=0)
        a, b, c = vertices[np.array(faces)].transpose(1, 0, 2)
        normals = np.cross(b - a, c - a)
        rows.append(
            dict(
                level=level,
                vertices=len(vertices),
                triangles=len(faces),
                area=np.linalg.norm(normals, axis=1).sum() / 2,
                volume=((a - center) * normals).sum() / 6,
            )
        )
        if level < 3:
            vertices, faces = subdivide(vertices, faces)
    np.testing.assert_allclose(
        [[v["area"], v["volume"]] for v in rows],
        np.tile([rows[0]["area"], rows[0]["volume"]], (4, 1)),
        atol=2e-13,
        rtol=0,
    )
    return rows


def intrinsic_curvature(squares):
    result = np.full(12, 2 * np.pi)
    for face in NATIVE_FACES:
        for a in face:
            b, c = [j for j in face if j != a]

            def e(u, v):
                return squares[tuple(sorted((u, v)))]

            x, y, z = map(float, (e(a, b), e(a, c), e(b, c)))
            result[a] -= np.arccos((x + y - z) / (2 * np.sqrt(x * y)))
    assert min(result) > 0 and abs(sum(result) - 4 * np.pi) < 1e-12
    return result.tolist()


def geometry(rng, name, rates):
    loaded = name != "resident_free"
    rows = {e: timings(rng, p) for e, p in rates.items()}
    exact = {e: Q(1) if loaded and min(e) < 2 else Q(25, 16) for e in rates}
    center = {e: v["mean"] ** 2 for e, v in rows.items()}
    ranges = {e: square(around_distance(v["interval"])) for e, v in rows.items()}
    v, edges, faces, _ = solve({e: float(x) for e, x in exact.items()}, loaded)
    measured, me, mf, _ = solve(center, loaded)
    cp = certify(v, edges, faces, {e: (x, x) for e, x in exact.items()}, loaded)
    data_cp = certify(measured, me, mf, ranges, loaded)
    assert (
        min(
            cp["all_face_support_margin_lower"],
            data_cp["all_face_support_margin_lower"],
        )
        > 0
    )
    area, vol, margin = measures(v, faces)
    darea, dvol, _ = measures(measured, mf)
    assert data_cp["volume_interval"][0] < vol < data_cp["volume_interval"][1]
    area_ci = face_area_total(NATIVE_FACES, ranges)
    assert area_ci[0] < area < area_ci[1]
    pre = None
    if loaded:
        raw, _, rf, _ = solve({e: float(x) for e, x in exact.items()}, False)
        bad = {str(k): m for k, m in measures(raw, rf)[2].items() if m < 0}
        assert set(bad) == {"(0, 1, 5)", "(0, 1, 7)"}
        pre = dict(
            concavity_witness_faces=bad,
            unfolded_diagonal_5_to_7=math.sqrt(3),
            native_0_to_1_surface_distance=1.0,
            native_0_to_1_ambient_chord=float(np.linalg.norm(v[0] - v[1])),
        )
    _, center_fit, offsets, wit = anti_survey(v)
    return dict(
        timed_edges={str(e): o for e, o in rows.items()},
        intrinsic_triangle_curvature=intrinsic_curvature(exact),
        first_triangulation=pre,
        closed_shell=dict(
            area=area,
            volume=vol,
            supports_minimum=min(margin.values()),
            sampled_area=darea,
            sampled_volume=dvol,
            sampled_area_interval=area_ci,
            subdivision=subdivision_data(v, faces),
        ),
        exact_certificate=cp,
        count_certificate=data_cp,
        antipodal_diagonals=dict(
            least_squares_center=center_fit.tolist(),
            distance_to_each_diagonal=offsets.tolist(),
            maximum_skew=float(wit[0][1]),
        ),
    )


def spherical(v):
    v = np.asarray(v)
    j = 1j * law.hat(v)
    p = (j @ j + j) / 2
    np.testing.assert_allclose(p @ p, p, atol=3e-15, rtol=0)
    assert abs(np.trace(p) - 1) < 2e-15
    full = np.zeros((6, 6), complex)
    full[:3, :3] = p
    return full


def angular_survey(rng):
    axes = [a for base in np.eye(3) for a in (base, -base)]
    standards = np.array([spherical(a) for a in axes])
    rows = []
    for v in np.vstack([AXES, np.eye(3), -np.eye(3)]):
        p = spherical(v)
        rates = np.array([(1 - law.probability(p, q)) / 2 for q in standards])
        # Distinct domain control: turning off the gate does not alter its already read sign.
        for a, rate in zip(axes, rates):
            assert abs(rate - (1 - ((1 + np.dot(a, v)) / 2) ** 2) / 2) < 3e-15
        rates = np.clip(rates, 0, 1)
        counts = rng.binomial(N_POLAR, rates)

        def ci(k):
            return [
                beta.ppf(ALPHA_PER / 2, k, N_POLAR - k + 1) if k else 0,
                beta.ppf(1 - ALPHA_PER / 2, k + 1, N_POLAR - k) if k < N_POLAR else 1,
            ]

        bands = [ci(k) for k in counts]
        vhat = 2 * (counts[1::2] - counts[::2]) / N_POLAR
        component_ci = [
            [2 * (bands[k + 1][0] - bands[k][1]), 2 * (bands[k + 1][1] - bands[k][0])]
            for k in (0, 2, 4)
        ]
        assert all(lo <= z <= hi for (lo, hi), z in zip(component_ci, v))
        rows.append(
            dict(
                minus_counts=counts.tolist(),
                direction=vhat.tolist(),
                component_interval=component_ci,
            )
        )
    opposites = []
    for i, n in enumerate(AXES):
        j = int(np.argmin(AXES @ n))
        if j <= i:
            continue
        defect = np.array(rows[i]["direction"]) + rows[j]["direction"]
        bands = np.array(rows[i]["component_interval"]) + rows[j]["component_interval"]
        upper = np.linalg.norm(np.max(abs(bands), axis=1))
        opposites.append(
            dict(
                pair=[i, j],
                estimated_norm_sum=np.linalg.norm(defect),
                upper_sum_norm=upper,
            )
        )
    return dict(
        shots_per_setting=N_POLAR,
        reference_directions=["+x", "-x", "+y", "-y", "+z", "-z"],
        ports=rows[:12],
        six_reference_controls=rows[12:],
        opposite_pairs=opposites,
    )


def main():
    args = argparse.ArgumentParser()
    args.add_argument("--write", action="store_true")
    opts = args.parse_args()
    rng = np.random.default_rng(SEED)
    protocol = json.loads((USB / "protocol.json").read_bytes())
    manifest = json.loads((USB / "manifest.json").read_bytes())
    assert (
        file_digest(USB / "protocol.json")
        == manifest["files"]["protocol.json"]["sha256"]
    )
    assert tuple(map(tuple, protocol["internal_seams"])) == NATIVE_EDGES
    assert file_digest(Path(law.__file__)) == protocol["candidate_sha256"]
    standard = native_reference_rates()
    source = native_loaded_rates()
    panels = {
        k: geometry(rng, k, standard if k == "resident_free" else source)
        for k in (
            "resident_free",
            "resident_negative_transfer",
            "resident_positive_transfer",
        )
    }
    sky = angular_survey(rng)
    ang = {tuple(d["pair"]): d["upper_sum_norm"] for d in sky["opposite_pairs"]}
    for p in panels.values():
        cp = p["count_certificate"]
        max_skew = cp["diameter_upper"] * (ang[(0, 3)] + ang[(5, 6)]) / 2
        p["max_skew_for_a_common_angular_center_inside"] = max_skew
    ref = panels["resident_free"]
    loaded = panels["resident_positive_transfer"]

    def observable(v, tag):
        return v["closed_shell"][tag]

    v0, v1 = [observable(p, "volume") for p in (ref, loaded)]
    a0, a1 = [observable(p, "area") for p in (ref, loaded)]
    fixed = a1 * (v0 / v1) ** (2 / 3)
    a0b, a1b = [observable(p, "sampled_area_interval") for p in (ref, loaded)]
    v0b, v1b = [p["count_certificate"]["volume_interval"] for p in (ref, loaded)]
    ratio = [a1b[k] / a0b[1 - k] * (v0b[k] / v1b[1 - k]) ** (2 / 3) for k in (0, 1)]
    assert ratio[0] > 1
    for k in ("resident_negative_transfer", "resident_positive_transfer"):
        p = panels[k]
        assert (
            p["count_certificate"]["skew_interval"][0]
            > p["max_skew_for_a_common_angular_center_inside"]
        )
    # Use the independent spectral observers’ finite entropy transfer.
    audit = json.loads((HERE.parent / "audit.json").read_bytes())
    output = dict(
        seed=SEED,
        familywise_risk=0.01,
        single_interval_risk=ALPHA_PER,
        usb_protocol_digest=file_digest(USB / "protocol.json"),
        candidate_digest=protocol["candidate_sha256"],
        archived_first_preparation=protocol["first_preparation"],
        previous_entropy_digest=file_digest(HERE.parent / "audit.json"),
        independent_entropy_transfer=audit["complete_label_readers"][
            "finite_coarse_entropy_contrast"
        ],
        proper_volume_assumption="convex Euclidean filling of the radar shell",
        panels=panels,
        oriented_angular_survey=sky,
        insertion=dict(
            area_ratio=a1 / a0,
            volume_ratio=v1 / v0,
            area_in_reference_volume_units=fixed,
            fixed_volume_area_ratio=fixed / a0,
            fixed_volume_area_ratio_count_interval=ratio,
        ),
        orientation_transfer=dict(
            exact_area_slope=0,
            exact_volume_slope=0,
            registered_entropy_slope=math.log(3) / 3,
        ),
    )
    encoded = json.dumps(output, indent=2, allow_nan=False) + "\n"
    target = HERE / "shell-receipts.json"
    if opts.write:
        target.write_text(encoded)
    else:
        assert json.loads(encoded) == json.loads(target.read_bytes())
    print(
        "Verified closed-shell source, two range arms, shape and independent angular standards."
    )
    print(json.dumps(output["insertion"], indent=2))
    for k, p in panels.items():
        print(
            k,
            p["count_certificate"]["volume_interval"],
            p["count_certificate"]["skew_interval"],
            p["max_skew_for_a_common_angular_center_inside"],
        )


if __name__ == "__main__":
    main()
