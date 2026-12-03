"""Predict the original sharp booked cohort from the matter preparation, then open both electrodes."""

import argparse
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path
from struct import pack
import subprocess

import numpy as np


HERE = Path(__file__).resolve().parent
RUN = "level202-r7904"
RELEASE = "20261203-electric-seams-v1"
RER = HERE.parents[4]
ARCHIVE = (
    Path("/Volumes/My Passport/OPH Universes/Reciprocal Seam")
    / RELEASE
    / "observations"
)
EXPECTED_MANIFEST = "c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac"
PROTOCOL = "564b6613ab8d5586cf459fb80386f682db08cd23e2f214d6e7bb0a8c818c1e14"


def check(condition, description):
    if not condition:
        raise ValueError(description)


def canonical(value):
    return json.dumps(value, sort_keys=True, separators=(",", ":")).encode()


def predict_charge(key, calibration, seed, shot):
    """Reconstruct the registered sharp single charge without reading any electric file row."""
    retry = 0
    while True:
        draw = sha256(
            b"reciprocal-seam-electric-stock\x00" + pack("<4Q", seed, shot, key, retry)
        ).digest()[0]
        if draw != 255:
            return calibration[1 + draw % 5]
        retry += 1


def run(archive, ldc):
    run_dir = archive / RUN
    manifest_path = run_dir / "manifest.json"
    check(
        sha256(manifest_path.read_bytes()).hexdigest() == EXPECTED_MANIFEST,
        "Native manifest differs",
    )
    manifest = json.loads(manifest_path.read_bytes())
    check(
        (manifest["run"], manifest["release"]) == (RUN, RELEASE),
        "Cut or release differs",
    )
    check(
        sha256((HERE / "blind_endpoint_protocol.md").read_bytes()).hexdigest()
        == PROTOCOL,
        "Cohort changed",
    )
    archive_audit = archive / "audits" / (RUN + "-defect-catalogue")
    subprocess.run(
        [
            "node",
            ldc / "tools/verify-discovery-register.mjs",
            RUN,
            archive_audit,
            manifest_path,
            archive_audit,
        ],
        check=True,
        capture_output=True,
    )
    directory = run_dir / "material"
    source = HERE.parents[1] / "coupled/electric_run.cpp"
    summary_path = directory / "electric-summary.json"
    check(
        sha256(summary_path.read_bytes()).hexdigest()
        == manifest["files"][RUN + "/material/electric-summary.json"]["sha256"],
        "Sharp summary differs",
    )
    summary = json.loads(summary_path.read_bytes())
    check(
        sha256(source.read_bytes()).hexdigest() == summary["producer_sha256"],
        "Charge sampler differs",
    )
    charge = summary["charge_thirds"]
    check(charge == [0, 1, 1, 1, 0, -3, -3], "Meter calibration differs")
    count = manifest["owners"]

    def array(name, dtype, width):
        info = manifest["files"][RUN + "/material/" + name]
        path = directory / name
        check(
            path.stat().st_size
            == info["bytes"]
            == count * np.dtype(dtype).itemsize * width,
            "Native layout differs",
        )
        return np.memmap(path, dtype=dtype, mode="r", shape=(count, width))

    graph = array("neighbors.u32", "<u4", 3)
    reverse = array("reverse.u8", "u1", 3)
    rows = array("rows.u8", "u1", 48)
    keys = array("keys.u64", "<u8", 1)
    core = array("core-mask.u8", "u1", 1)
    predictions = []
    start = count // 2
    for a in range(start, start + 512):
        if rows[a, 22] != 1:
            continue
        s = int(rows[a, 23])
        check(0 <= s < 3, "Invalid booked port")
        b, t = int(graph[a, s]), int(reverse[a, s])
        check(
            b < count and 0 <= t < 3 and graph[b, t] == a and reverse[b, t] == s,
            "Nonreciprocal gate",
        )
        sites = [a, b, *graph[a].tolist(), *graph[b].tolist()]
        if any(x >= count or not core[x, 0] for x in sites):
            continue
        if not all(np.array_equal(rows[x, :2], [1, 1]) for x in (a, b)):
            continue
        check(
            rows[a, 7] & (1 << s) and rows[b, 7] & (1 << t),
            "Gate is not mutually enrolled",
        )
        qa, qb = (
            predict_charge(int(keys[x, 0]), charge, summary["seed"], summary["shot"])
            for x in (a, b)
        )
        predictions.append(
            dict(
                source=a,
                receiver=b,
                source_slot=s,
                receiver_slot=t,
                source_charge_thirds=qa,
                receiver_charge_thirds=qb,
                source_change_thirds=qb - qa,
            )
        )
    check(len(predictions) > 0, "Empty test")
    homes = [w[k] for w in predictions for k in ("source", "receiver")]
    check(len(set(homes)) == len(homes), "Overlapping booked pairs")

    # These are retrospective predictions from disjoint input columns, not time-stamped archive forecasts.
    digest = sha256(canonical(predictions)).hexdigest()
    electric = array("electric.i8", "i1", 8)
    counts = Counter()
    scores = Counter()
    for w in predictions:
        a, b, s, t = (
            w[k] for k in ("source", "receiver", "source_slot", "receiver_slot")
        )
        qa, qb, expected = (
            w[k]
            for k in (
                "source_charge_thirds",
                "receiver_charge_thirds",
                "source_change_thirds",
            )
        )
        check(
            tuple(map(int, electric[a, 5:8])) == (qa, qa, s)
            and tuple(map(int, electric[b, 5:8])) == (qb, qb, t),
            "Predicted material or booked seam differs",
        )
        p, q = int(electric[a, s]), int(electric[b, t])
        forward = [int(electric[a, 3]) - p, int(electric[b, 3]) - q]
        returned = [int(electric[a, 4]) - p, int(electric[b, 4]) - q]
        check(
            p != -128 and p == -q and returned == [0, 0],
            "Initial reference or inverse differs",
        )
        counts[expected] += 1
        models = {
            "registered_exchange": [expected, -expected],
            "disconnected_field": [0, 0],
            "reversed_orientation": [-expected, expected],
            "same_sign_at_both_owners": [expected, expected],
        }
        for name, guess in models.items():
            scores[name] += guess == forward
        check(forward == models["registered_exchange"], "Prediction failed")
        w.update(read_forward_thirds=forward, read_return_thirds=returned)
    return dict(
        schema="oph.ow12.archived-gate-companion.v1",
        run=RUN,
        release=RELEASE,
        native_manifest_sha256=EXPECTED_MANIFEST,
        cohort_protocol_sha256=PROTOCOL,
        original_electric_sha256=summary["electric_sha256"],
        forecast_sha256=digest,
        original_shot=summary["shot"],
        window_start=start,
        window_size=512,
        retained_single_bookings=len(predictions),
        fractional=sum(n for k, n in counts.items() if k % 3),
        signed_counts_thirds=dict(sorted(counts.items())),
        exact_vector_matches=dict(scores),
        cases=predictions,
        scope="Original sharp single-stock archive on the same gate cohort. The electrical changes are measured against each native starting electrode. The fresh balanced twelve-port chemistry is a different preparation.",
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--archive", type=Path, default=ARCHIVE)
    cli.add_argument("--ldc", type=Path, default=RER.parent / "large-defect-collider")
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    output = HERE / "archived-gate-comparison.json"
    result = run(args.archive, args.ldc)
    content = json.dumps(result, indent=2) + "\n"
    if args.verify:
        check(output.read_text() == content, "Archived companion changed")
    else:
        output.write_text(content)
    print(
        result["retained_single_bookings"],
        result["signed_counts_thirds"],
        result["exact_vector_matches"],
    )
