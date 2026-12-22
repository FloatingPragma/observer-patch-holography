"""Verify raw hashes and reconstruct the principal comparisons independently of analyze.py."""

import hashlib
import json
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent


def read(name):
    return json.loads((HERE / name).read_text())


def main():
    actual = read("results.json")
    for manifest, receipt in [
        ("acquisition.json", "observer_records.npz"),
        ("long_acquisition.json", "long_records.npz"),
        ("local_calibrations.json", "local_calibrations.npz"),
    ]:
        rows = read(manifest)["jobs"]
        with np.load(HERE / receipt) as data:
            for name, v in rows.items():
                arr = data[name]
                assert hashlib.sha256(arr.tobytes()).hexdigest() == (
                    v.get("raw_sha256") or v.get("sha256")
                )
    local = read("local_calibrations.json")
    r = local["rooms"][0]
    cap = actual["spectrally_matched_source"]
    assert cap is not None
    with (
        np.load(HERE / "local_calibrations.npz") as small,
        np.load(HERE / "long_records.npz") as big,
    ):
        condition = []
        mixture = []
        for code in range(4, 10):
            records = small[f"calibrated_cap_{code}"]
            hits = records[:, 2 + r["receiver"]] <= 256
            observed = cap["arms"][f"calibrated_cap_{code}"]["receiver"]
            assert int(hits.sum()) == observed["count"]
            (condition if code <= 7 else mixture).append(hits.mean())
        np.testing.assert_allclose(
            (condition[0] + condition[3] - condition[1] - condition[2]) / 12,
            cap["predicted_12_link_change"],
        )
        np.testing.assert_allclose(
            mixture[1] - mixture[0], cap["observed_12_link_change"]
        )
        timing = read("collar-timing.json")["clocks"]
        for code, arm in [(8, "low_transfer"), (9, "high_transfer")]:
            records = small[f"calibrated_cap_{code}"]
            receiver = (
                records[:, 2:]
                .reshape(len(records), 8, -1)[:, :, r["receiver"]]
                .astype(int)
            )
            duration = np.where(
                receiver[:, 7] <= 256, receiver[:, 7] - receiver[:, 6], 257
            )
            for name, times in zip(
                (
                    "first_internal",
                    "polarimeter_a",
                    "polarimeter_b",
                    "duration_8_to_32",
                ),
                (receiver[:, 0], receiver[:, 4], receiver[:, 5], duration),
                strict=True,
            ):
                counts = timing[name][arm]
                values, frequencies = np.unique(times, return_counts=True)
                assert (
                    dict(zip(map(str, values), map(int, frequencies), strict=True))
                    == counts["observed_histogram"]
                )
                completed = sorted(int(t) for t in times if t <= 256)
                assert len(completed) == counts["completed"]
                assert completed[(len(completed) - 1) // 2] == counts["per_time_median"]
                assert len(times) - len(completed) == counts["timeouts"]
        trials = hits_all = 0
        for i, room in enumerate(local["rooms"]):
            C = len(room["cell_ids"])
            s, t = room["source"], room["receiver"]
            assert room["geometry"][s][t] == 12
            # Independently recover live path distances by graph relaxation.
            edges = np.array(room["local_edges"]) // 12
            depth = np.full(C, 1000)
            depth[s] = 0
            for _ in range(C):
                for u, v in edges:
                    depth[u], depth[v] = (
                        min(depth[u], depth[v] + 1),
                        min(depth[v], depth[u] + 1),
                    )
            assert depth[t] == 12
            for epoch in (0, 9, 32):
                data = (big if i < 3 else small)[f"c{i}_primary_{epoch}"]
                detector = data[:, 2 + t]
                assert min(detector) > depth[t]
                v = actual["readings"][f"{i}_{epoch}"]
                np.testing.assert_allclose(detector.mean(), v["native_time"]["mean"])
                # Direct sum of independent patch mean timestamps, keeping
                # both readings on each patch in the same preparation.
                summed = 0
                for patch in local["patches"]:
                    if patch["room"] != i:
                        continue
                    j = patch["step"]
                    timestamps = small[f"p{i}_{j}_{9 * (epoch % 2)}"].astype(float)
                    summed += np.mean(timestamps[:, patch["to_index"]])
                    if j > 1:
                        summed -= np.mean(timestamps[:, patch["from_index"]])
                np.testing.assert_allclose(summed, v["short_forecast"]["mean"])
                hits_all += int((detector <= 256).sum())
                trials += len(detector)
    assert hits_all == actual["verdict"]["all_long_hits"] == trials
    probe = read("independent-probe.json")
    with np.load(HERE / "independent-probe.npz") as records:
        assert sum(len(a) for a in records.values()) == probe["total"]
        for key, arr in records.items():
            assert hashlib.sha256(arr.tobytes()).hexdigest() == probe["sha256"][key]
        for col, endpoint in [(2, "first_internal"), (3, "polarimeter_a")]:
            data = probe["endpoints"][endpoint]
            contrasts = []
            for mode in range(4, 10):
                probabilities = []
                for probe_on in (0, 1):
                    key = f"pair{mode}_probe{probe_on}"
                    column = records[key][:, col]
                    event = column <= probe["horizon"]
                    assert int(event.sum()) == data["arms"][key]["hits"]
                    probabilities.append(event.mean())
                contrasts.append(probabilities[1] - probabilities[0])
            np.testing.assert_allclose(
                contrasts[5] - contrasts[4], data["measured_at_horizon"]
            )
            expected = (contrasts[0] - contrasts[1] - contrasts[2] + contrasts[3]) / 12
            np.testing.assert_allclose(expected, data["pure_prediction_at_horizon"])
    assert read("full_board_check.json")["whole_comparisons"] == 16 * (
        30 * 81920 + 4 * (3 * 81920 // 2)
    )
    formation = read("formation-emitters.json")
    component_counts = formation["active_component_sizes_histogram"]
    assert (
        max(size for size, count in enumerate(component_counts) if count) + 1
        == formation["final_shared_sign_distance_upper"]
        < 12
    )
    assert formation["excluded_cell_origins"] == formation["cells"]
    for screen in read("deep_cut.json")["screens"]:
        assert sum(v["ports"] for v in screen["blocks"]) == screen["sampled_ports"]
        resolved = sum(
            r["ports"] - len(r["possible_after_following_complete_components"])
            for r in screen["blocks"]
        )
        assert screen["excluded_after_following_components"] == resolved
        largest = max(row["max_incident_component_cells"] for row in screen["blocks"])
        assert largest + 1 == screen["final_shared_sign_distance_upper"]
    print(
        f"Independently verified {trials} long flights, eight recovered path lengths, the fixed-marginal source contrast, all eight held timing histograms and {probe['total']} independent-probe histories."
    )


if __name__ == "__main__":
    main()
