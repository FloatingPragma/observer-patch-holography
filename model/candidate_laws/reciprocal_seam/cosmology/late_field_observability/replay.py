"""Exact visibility and finite prediction for the archived late Level 202 field."""

import argparse
from hashlib import file_digest, sha256
import json
from pathlib import Path

import sympy as sp


HERE = Path(__file__).resolve().parent
RUN = "level202-r3000"
RUN_SHA = "4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47"
RELEASE = "20261203-electric-seams-v1"


def require(condition, detail):
    if not condition:
        raise ValueError(detail)


def key(a, b):
    return tuple(sorted((a, b), key=int))


def study(archive):
    folder = archive / RUN
    raw = (folder / "manifest.json").read_bytes()
    run = json.loads(raw)
    require(sha256(raw).hexdigest() == RUN_SHA and run["release"] == RELEASE and run["run"] == RUN,
            "Wrong Level 202 release")
    chart_path = folder / "face-field/manifest.json"
    data = chart_path.read_bytes()
    chart_sha = sha256(data).hexdigest()
    require(chart_sha == run["files"][f"{RUN}/face-field/manifest.json"]["sha256"], "Wrong field chart")
    m = json.loads(data)
    require(m["initial_face_field"] == 0 and m["field_step"] == "1/3" and m["denominator"] == "9^tick" and
            m["ticks"] == 3000 and m["seed"] == run["seed"], "Unmatched field experiment")
    edges = {tuple((a, b)): i for i, (a, b, _) in enumerate(m["chart_edges_and_initial_outward_thirds"])}
    locations = list(edges)
    e0 = sp.Matrix([v for _, _, v in m["chart_edges_and_initial_outward_thirds"]])
    faces = m["declared_faces_by_offset"]
    N = len(faces)
    require(N == 27 and len(edges) == len(e0) == 193, "Changed finite chart extent")
    C = sp.zeros(len(edges), N)
    for j, face in enumerate(faces):
        require(len(set(face)) == len(face) in (5, 6), "Not a closed chart face")
        for a, b in zip(face, face[1:] + face[:1], strict=True):
            rim = key(a, b)
            C[edges[rim], j] = 1 if rim == (a, b) else -1
    K = C.T * C
    require(K.det() != 0, "Face circulations are dependent")
    spectral_bound = int(max(sum(map(abs, K.row(j))) for j in range(N)))
    require(spectral_bound == 11 and spectral_bound < 36, "Unit-modulus mode condition is not certified")
    nodes = sorted({a for e in edges for a in e}, key=int)
    incidents = sp.zeros(len(nodes), len(edges))
    for (i, j), t in edges.items():
        incidents[nodes.index(i), t] = 1
        incidents[nodes.index(j), t] = -1
    require(incidents * C == sp.zeros(len(nodes), N), "Circulation changes a Gauss readout")
    receiving = m["receivers_by_offset"]
    L = C[[edges[tuple(e)] for e in receiving], :]
    hidden_vectors = [sp.eye(N)[:, 2], sp.eye(N)[:, 3] - sp.eye(N)[:, 5] - sp.eye(N)[:, 8] + sp.eye(N)[:, 13]]
    hidden = []
    supports = []
    for lam, v in zip((6, 7), hidden_vectors, strict=True):
        w = C * v
        require(K * v == lam * v and L * v == sp.zeros(2, 1) and w != sp.zeros(len(edges), 1),
                "The exact hidden circulation failed")
        support = [i for i, word in enumerate(w) if word]
        supports.append(set(support))
        first = support[0]
        require(e0.dot(w) == 0, "The archived input projected onto a hidden mode")
        hidden.append({"face_eigenvalue": lam, "integer_face_coefficients": [int(a) for a in v],
                       "full_chart_initial_projection_numerator": int(e0.dot(w)),
                       "nonzero_seams": len(support), "extra_reader": locations[first],
                       "extra_reader_initial_signal_under_unit_mode_shift": int(w[first]),
                       "extra_reader_first_tick_increment_under_unit_mode_shift": str(-sp.Rational(lam, 9) * w[first])})
    require(not supports[0] & supports[1], "A single seam could directly see both blind modes")

    # Certify exact rank: a rank-25 prefix proves the lower bound and the
    # two exact invisible eigenvectors prove the upper bound for all waits.
    # An earlier prefix is computed exactly to check the first decisive wait.
    probe = L
    observability = L
    rung = 1
    while observability.rank() < 25 and rung < N:
        probe = probe * K
        observability = observability.col_join(probe)
        rung += 1
    require(observability.rank() == 25, "The identified blind span is not complete")
    new_rows = C[[min(s) for s in supports], :]
    require(observability.col_join(new_rows * K).rank() == 27, "The two new readers do not close the finite visibility gap")

    # Remove the two invisible factors from the face polynomial. A mode with
    # eigenvalue Lambda obeys X(n+2)=(18-Lambda) X(n+1)-81 X(n) on
    # X(n)=9^n E(n). Each factor thus maps to z^2-(18-Lambda)z+81.
    # The extra root z=9 accounts for arbitrary static offsets at the receivers.
    x, z = sp.symbols("x z")
    poly = sp.Poly(K.charpoly(x).as_expr(), x)
    visible, rem = poly.div(sp.Poly((x - 6) * (x - 7), x))
    require(rem.is_zero and visible.degree() == 25, "Cannot remove the two independent blind directions")
    middle = sp.Poly(18*z - z**2 - 81, z)
    rz = sp.Poly(0, z)
    for power in range(26):
        rz += visible.nth(power) * middle**power * sp.Poly(z**(25-power), z)
    recurrence = (rz * sp.Poly(z - 9, z)).monic()
    require(recurrence.degree() == 51 and all(coef.is_Integer for coef in recurrence.all_coeffs()),
            "Prediction is not monic integer order 51")
    lag_coeffs = [int(a) for a in recurrence.all_coeffs()[1:]]

    # Observe the first 51 ticks, predict the rest without using subsequent
    # observations as inputs, and check both reported signs at every tick.
    ticks = folder / "face-field/ticks.ndjson"
    timeline = [[], []]
    with ticks.open("rb") as stream:
        time_sha = file_digest(stream, "sha256").hexdigest()
        require(time_sha == run["files"][f"{RUN}/face-field/ticks.ndjson"]["sha256"], "Field history digest mismatch")
        stream.seek(0)
        for t, raw in enumerate(stream):
            row = json.loads(raw)
            out = [int(word, 16) for word in row["outward_numerators_hex"]]
            peer = [int(word, 16) for word in row["peer_numerators_hex"]]
            require(row["tick"] == t and len(peer) == len(out) == 2 and out == [-v for v in peer],
                    f"Clock or opposite endpoint words mismatch at tick {t}")
            for bank, value in zip(timeline, out, strict=True):
                if t < 51:
                    bank.append(value)
                else:
                    forecast = -sum(c * bank[-i] for i, c in enumerate(lag_coeffs, start=1))
                    require(forecast == value, f"Forecast misses a signed receiver at {t}")
                    bank.append(forecast)
    require(len(timeline[0]) == len(timeline[1]) == 3001, "Incomplete field history")

    return {"release": RELEASE, "run": RUN, "manifest_sha256": RUN_SHA,
            "field_chart_sha256": chart_sha, "electric_kernel_sha256": run["electric_kernel_sha256"],
            "signed_series_sha256": time_sha, "zero_initial_face_field": True,
            "enrolled_seams_in_chart": len(edges), "independent_face_circulations": N,
            "face_gram_max_absolute_row_sum": spectral_bound,
            "all_active_free_mode_factors_have_unit_modulus": True,
            "receiver_seams": receiving, "observable_active_initial_dimension": 25,
            "joint_readout_reaches_visible_rank_after_field_steps": rung,
            "invisible_eigenmodes": hidden, "seam_supports_of_two_hidden_modes_are_disjoint": True,
            "at_least_two_new_fixed_seam_locations_required_in_this_class": True,
            "rank_with_one_extra_increment_at_each_specified_seam": 27,
            "causal_recurrence_for_9_to_tick_times_flux_monic_tail": lag_coeffs,
            "seed_ticks_0_through_50": 51, "heldout_ticks_51_through_3000": 2950,
            "exact_two_receiver_forecasts": 5900, "maximum_forecast_error_in_exact_numerator": 0,
            "scope": "Exact closed free face chart on the registered relative electric fields, not radiation transfer, thermometry or polarization data."}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    receipt = json.dumps(study(args.archive), indent=2, allow_nan=False) + "\n"
    if args.verify:
        require(receipt == (HERE / "receipt.json").read_text(), "Receipt mismatch")
    else:
        print(receipt, end="")


if __name__ == "__main__":
    main()
