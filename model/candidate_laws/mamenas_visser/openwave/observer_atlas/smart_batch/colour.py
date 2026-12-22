"""Fuse a transported pin with independently tagged or correlated local stocks."""

import json

import numpy as np

from ...row_22.transported_fusion import measure as bench
from .records import counts, digest, radius

SHOTS = 2**27
SEEDS = (302201, 302203)
ARMS = ("independent", "shared", "local_only")
ASSAYS = ("AB", "AC", "BC", "AB_then_BC")


def acquire():
    archive = json.loads(bench.STOCK.read_bytes())
    chart = bench.geometry(0)
    all_stations = {}
    for seed, lab in zip(SEEDS, bench.contacts.LABS, strict=True):
        rng = np.random.default_rng(seed)
        source = archive["stations"][str(lab)]
        writer = source["writer"]
        posted, pin, blank, turn = bench.stock_source(writer)
        frame, _ = bench.contacts.eigensystem(turn)
        projectors = [np.outer(v, v.conj()) for v in frame.T]
        weights = np.diag(frame.conj().T @ pin @ frame).real
        np.testing.assert_allclose(
            sum(w * p for w, p in zip(weights, projectors)), pin, atol=2e-13, rtol=0
        )
        assert writer["null_runs"][-1]["s"] == 0
        np.testing.assert_array_equal(
            bench.law.seam_kraus(bench.contacts.EDGE, 0)[1][3:, 3:], np.eye(3)
        )
        routes = {}
        for a, b in bench.EXITS:
            registered_path = source["boards"]["20"]["held_work"]["distances"]["5"][
                "shortest_route"
            ]
            labels = (chart["gateway"][a][b], chart["gateway"][b][a])
            assert not chart["mask"](registered_path) & chart["mask"]([a, b])
            bench.cross_plan(
                tuple(sorted(chart["gateway"][a].values())),
                tuple(sorted(chart["gateway"][b].values())),
                *labels,
            )
            work_rows = []
            for projector in projectors:
                returned, work = bench.write_and_read(
                    projector, posted, "pin", writer, a > b
                )
                delivered = bench.delivery(returned, blank, labels)
                work_rows.append(np.outer(work, [p for p, _ in delivered]))
            np.testing.assert_allclose(
                work_rows, np.broadcast_to(work_rows[0], (3, 4, 4)), atol=2e-13, rtol=0
            )
            stages = work_rows[0]
            routes[f"{a}-{b}"] = {}
            for arm in ARMS:
                rows = {}
                for assay in ASSAYS:
                    laws = []
                    for projector in projectors:
                        if arm == "independent":
                            law = bench.receiver_rows(projector, pin, assay)
                        elif arm == "shared":
                            law = bench.receiver_rows(projector, projector, assay)
                        else:
                            law = sum(
                                w * bench.receiver_rows(projector, ref, assay)
                                for w, ref in zip(weights, projectors)
                            )
                        laws.append(law)
                    terminal = np.asarray(weights) @ np.asarray(laws)
                    joint = []
                    for stage in stages:
                        # Work outcome, three null-posting refusals, then stay/terminal
                        # for each of the two signs on the admitted gateway comparison.
                        joint.append(
                            np.r_[
                                stage.sum() * np.array([4, 2, 2]) / 9,
                                stage[0] / 9,
                                stage[1] * terminal / 9,
                                stage[2] / 9,
                                stage[3] * terminal / 9,
                            ]
                        )
                    bank = counts(rng, joint, SHOTS)
                    width = len(terminal)
                    arrived = bank[:, 4 : 4 + width].sum(axis=0) + bank[
                        :, 5 + width :
                    ].sum(axis=0)
                    signs = (
                        np.array([1, -1, -1, 1]) if width == 4 else np.array([1, -1])
                    )
                    if arm == "shared" or (arm == "local_only" and assay == "BC"):
                        prediction = 1.0
                    elif width == 4 and arm == "independent":
                        prediction = sum(weights**3)
                    else:
                        prediction = sum(weights**2)
                    estimate = float(arrived @ signs / arrived.sum())
                    error = radius(int(arrived.sum()), 2)
                    np.testing.assert_allclose(
                        terminal @ signs, prediction, atol=2e-13, rtol=0
                    )
                    assert abs(estimate - prediction) <= error
                    rows[assay] = {
                        "counts": bank.tolist(),
                        "arrivals": int(arrived.sum()),
                        "reading": estimate,
                        "radius": error,
                        "forecast": float(prediction),
                    }
                # Separate cohorts of successful transfers and each local standard.
                arrival_probability = float((stages[:, 1::2].sum()) / 9)
                line_counts = [
                    counts(
                        rng,
                        np.r_[1 - arrival_probability, arrival_probability * weights],
                        SHOTS,
                    )
                ]
                line_counts.extend(counts(rng, weights, SHOTS) for _ in range(2))
                for line in line_counts:
                    measured = line[-3:]
                    assert np.max(abs(measured / measured.sum() - weights)) <= radius(
                        int(measured.sum())
                    )
                rows["one_port_counts"] = [line.tolist() for line in line_counts]
                routes[f"{a}-{b}"][arm] = rows
            data = routes[f"{a}-{b}"]
            independent, shared, local_only = [data[k]["AB_then_BC"] for k in ARMS]
            assert (
                shared["reading"] - independent["reading"]
                > shared["radius"] + independent["radius"]
            )
            assert (
                shared["reading"] - local_only["reading"]
                > shared["radius"] + local_only["radius"]
            )
        all_stations[lab] = {
            "seed": seed,
            "routes": routes,
            "line_weights": weights.tolist(),
        }
    return {
        "writer_sha256": digest(bench.STOCK),
        "shots": SHOTS,
        "stations": all_stations,
    }
