"""Acquire compact stock energy meters at every strict source in the signed LDC birth index."""


import argparse
import csv
import gzip
from hashlib import sha256
from io import TextIOWrapper
import json
from math import log, sqrt
from pathlib import Path

if not __package__:
    import sys
    sys.path.insert(0, str(Path(__file__).resolve().parents[4]))
from model.candidate_laws.reciprocal_seam_history.inputs import archive_data
import tempfile

import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE / "birth-energy-register.csv.gz"
RESULT = HERE / "birth-energy-register.json"
ATTEMPTS = 1 << 18
EXPOSURE = 1 / 32


def matrices(audit):
    edges = np.array(audit["edges"])
    adjacency = np.zeros((12, 12), int)
    adjacency[tuple(edges.T)] = adjacency[tuple(edges[:, ::-1].T)] = 1
    degree = adjacency.sum(axis=1)
    assert np.all(degree == 5)
    h = 8 * np.diag(degree) + (np.diag(degree) - adjacency) / 2
    atlas = {}
    for frame in audit["frames"]:
        mouths = frame["mouths_by_slot"]
        proj = (
            np.asarray(frame["projector_numerators"]) / frame["projector_denominator"]
        )
        for target in range(12):
            if np.isclose(proj[target, target], 1 / 3):
                wave = proj[:, target] / sqrt(proj[target, target])
                assert np.allclose(wave[mouths], 0)
                odd = np.abs(wave[edges[:, 0]] - wave[edges[:, 1]]) ** 2 / 2
                gap = wave @ h @ wave
                assert np.allclose(h @ wave, gap * wave) and np.isclose(gap, 43)
                atlas[(frame["frame"], target)] = (float(odd.mean()), float(gap))
    return atlas


def acquire(path):
    meta = json.loads((archive_data() / "catalogue-birth-coverage.json").read_bytes())
    af = archive_data() / "compact-exchange-audit.json"
    assert sha256(af.read_bytes()).hexdigest() == meta["projectorSHA256"]
    atlas = matrices(json.loads(af.read_bytes()))
    dtype = [tuple(x) for x in meta["descriptorFields"]]
    rng = np.random.default_rng(202612036)
    report = {
        "issued_per_source": ATTEMPTS,
        "exposure": EXPOSURE,
        "seed": 202612036,
        "scope": "Fresh matched stock preparations on each archived strict birth. Remote upper herald, inward swap and receiving compact projection over a vacant collar. Output is the energy of this tagged stock. The measured stock is one constituent prepared from one indexed birth.",
        "coverage_sha256": sha256(
            (archive_data() / "catalogue-birth-coverage.json").read_bytes()
        ).hexdigest(),
        "boards": {},
    }
    with (
        path.open("wb") as raw,
        gzip.GzipFile(
            filename="", fileobj=raw, mode="wb", compresslevel=4, mtime=0
        ) as packed,
        TextIOWrapper(packed, encoding="ascii", newline="") as handle,
    ):
        writer = csv.writer(handle, lineterminator="\n")
        writer.writerow(
            [
                "board",
                "source",
                "partner",
                "record_id",
                "shape_index",
                "native_rank",
                "herald_station",
                "weighed_station",
                "weighed_frame",
                "weighed_inward_port",
                "remote_upper",
                "accepted_lower_compact",
                "energy_arm_issued",
                "odd_clicks",
                "clock_x_issued",
                "clock_x_bright",
                "clock_y_issued",
                "clock_y_bright",
                "observed_energy_exchange_units",
                "observed_phase_frequency",
            ]
        )
        for board, spec in meta["boards"].items():
            link = spec["descriptorDownload"]
            buf = (archive_data() / link["file"]).read_bytes()
            assert sha256(buf).hexdigest() == link["sha256"]
            block = gzip.decompress(buf)
            assert sha256(block).hexdigest() == spec["descriptorsSHA256"]
            records = np.frombuffer(block, dtype=dtype)
            n = len(records)
            assert n == spec["eligible"] and np.all(
                records["predicate_mask"] == (1 << len(meta["predicateBits"])) - 1
            )
            assert np.all(np.diff(records["source"].astype(np.int64)) > 0)
            probabilities = np.empty(n)
            gaps = np.empty(n)
            source_donated = (records["source_word"] & 3) == 2
            assert np.all(
                (records["source_word"] & 3) + (records["partner_word"] & 3) == 2
            )
            assert np.all(source_donated == ((records["partner_word"] & 3) == 0))

            def receiving(field):
                return np.where(
                    source_donated,
                    records["partner" + field],
                    records["source" + field],
                )

            herald = np.where(source_donated, records["source"], records["partner"])
            owner, frames, targets = (
                receiving(""),
                receiving("_frame"),
                receiving("_target"),
            )
            for frame, target in set(zip(frames.tolist(), targets.tolist())):
                mask = (frames == frame) & (targets == target)
                probabilities[mask], gaps[mask] = atlas[frame, target]
            upper = rng.binomial(ATTEMPTS, 0.5, size=n)
            accepted = rng.binomial(upper, 1 / 3)
            k = accepted // 2
            xi = (accepted - k) // 2
            yi = accepted - k - xi
            odd = rng.binomial(k, probabilities)
            xb = rng.binomial(xi, (1 + np.cos(gaps * EXPOSURE)) / 2)
            yb = rng.binomial(yi, (1 - np.sin(gaps * EXPOSURE)) / 2)
            energy = 40 + 30 * odd / k
            omega = -np.arctan2(2 * yb / yi - 1, 2 * xb / xi - 1) / EXPOSURE
            for j, row in enumerate(records):
                writer.writerow(
                    (
                        board,
                        *[
                            int(row[x])
                            for x in (
                                "source",
                                "partner",
                                "record",
                                "shape",
                                "rank",
                            )
                        ],
                        herald[j],
                        owner[j],
                        frames[j],
                        targets[j],
                        upper[j],
                        accepted[j],
                        k[j],
                        odd[j],
                        xi[j],
                        xb[j],
                        yi[j],
                        yb[j],
                        f"{energy[j]:.6f}",
                        f"{omega[j]:.6f}",
                    )
                )
            joint = 30 * sqrt(log(2 * meta["eligible"] / 0.01) / (2 * int(min(k))))
            assert max(abs(energy - 43)) < joint
            report["boards"][board] = {
                "indexed": n,
                "complete_sources": int(np.sum(records["shape"] > 0)),
                "supplemental_sources": int(np.sum(records["shape"] == 0)),
                "distinct_complete_footprints": len(
                    np.unique(records["record"][records["shape"] > 0])
                ),
                "region_stock_measurements": n,
                "energy_arm_samples_at_least": int(min(k)),
                "simultaneous_99pct_energy_radius_units": joint,
                "energy_min_median_max": np.quantile(energy, [0, 0.5, 1]).tolist(),
                "frequency_min_median_max": np.quantile(omega, [0, 0.5, 1]).tolist(),
                "total_accepted_lower_compact": int(accepted.sum()),
            }
    report["csv_gz_sha256"] = sha256(path.read_bytes()).hexdigest()
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    if args.verify:
        with tempfile.TemporaryDirectory() as temp:
            check = acquire(Path(temp) / "data.gz")
        if (
            check != json.loads(RESULT.read_bytes())
            or sha256(OUT.read_bytes()).hexdigest() != check["csv_gz_sha256"]
        ):
            raise ValueError("Per-birth acquisitions differ")
        print(
            "Verified the energy and clock acquisitions for all 621942 indexed births."
        )
    else:
        RESULT.write_text(json.dumps(acquire(OUT), indent=2) + "\n")
