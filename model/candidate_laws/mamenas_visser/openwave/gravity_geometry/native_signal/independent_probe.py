"""Acquire and independently check a two-input receiver with a collar halfway along its path."""

import argparse
import hashlib
import json
import math
from pathlib import Path
import subprocess
import tempfile

import numpy as np
from scipy.stats import beta

HERE = Path(__file__).resolve().parent
HORIZON = 96
FAMILY = 24  # Twelve independent arms and two recorded endpoints.
WEIGHTS = np.array([1, -1, -1, 1], dtype=float) / 12
ARMS = (("minus", 8), ("plus", 9))


def key(mode, probe):
    return f"pair{mode}_probe{probe}"


def inputs():
    from local_ruler import itinerary

    design = json.loads((HERE / "local_calibrations.json").read_text())
    room = design["rooms"][0]
    path = itinerary(room)
    seam = design["selected_spectral_seam"]
    assert seam == [0, 5] and len(path) == 13
    launch, collar, receiver = path[0], path[6], path[12]
    graph = np.array(room["geometry"])
    assert [
        graph[launch, collar],
        graph[collar, receiver],
        graph[launch, receiver],
    ] == [6, 6, 12]
    return room, seam, launch, collar, receiver


def quiet_board(work, room, seam):
    from long_signal import export_board

    # The quiet host uses its own declared uniform sectors. Its geometry is the
    # full active component recovered and verified from both L6 gateway records.
    sectors = np.zeros(12 * (max(room["cell_ids"]) + 1), dtype=np.uint8)
    return export_board(work, room, sectors, tuple(seam), archived=False)


def acquire(work, threads, room, seam, launcher, collar, receiver):
    exe = work / "propagation"
    subprocess.run(
        [
            "c++",
            "-std=c++17",
            "-O3",
            "-ffp-contract=off",
            "-pthread",
            str(HERE / "propagation.cpp"),
            "-o",
            str(exe),
        ],
        check=True,
    )
    records = {}
    for probe in (0, 1):
        lines = []
        for mode in range(4, 10):
            size = 1024 if mode < 8 else 4096
            # Distinct seeds, with no common tape across treatment cells.
            seed = 170002771 + 7841 * mode + 659983 * probe
            lines.append(
                f"{key(mode, probe)} 5 {mode} {collar} 0 {size} {HORIZON} {seed}\n"
            )
        jobs = work / "jobs"
        jobs.write_text("".join(lines))
        command = [
            str(exe),
            str(work / "board.bin"),
            str(jobs),
            str(work),
            str(threads),
            "1",
            "0",
            *map(str, seam),
        ]
        if probe:
            command.append(str(launcher))
        subprocess.run(command, check=True, stdout=subprocess.DEVNULL)
        for mode in range(4, 10):
            name = key(mode, probe)
            raw = np.fromfile(work / (name + ".raw"), dtype="<u2").reshape(
                -1, 2 + 8 * len(room["cell_ids"])
            )
            records[name] = raw[
                :, [0, 1, 2 + receiver, 2 + 4 * len(room["cell_ids"]) + receiver]
            ].copy()
    return records


def binomial(n, hits):
    tail = 0.01 / (2 * FAMILY)
    lo = beta.ppf(tail, hits, n - hits + 1) if hits else 0.0
    hi = beta.ppf(1 - tail, hits + 1, n - hits) if hits < n else 1.0
    return [lo, hi]


def evaluate_curve(terms, cdfs, intervals):
    forecast = sum(w * cdfs[name] for name, w in terms)
    lower = sum(w * intervals[name][int(w < 0)] for name, w in terms)
    upper = sum(w * intervals[name][int(w >= 0)] for name, w in terms)
    return forecast, [lower, upper]


def reduce(records, room, seam, launcher, collar, receiver):
    out = {}
    for col, detector in [(2, "first_internal"), (3, "polarimeter_a")]:
        arms, cdfs, bands = {}, {}, {}
        for mode in range(4, 10):
            for probe in (0, 1):
                name = key(mode, probe)
                raw = records[name]
                times = raw[:, col]
                n = 1024 if mode < 8 else 4096
                assert raw.shape == (n, 4)
                if mode < 8:
                    assert np.all(raw[:, 0] == mode - 4)
                assert np.all((1 <= times) & (times <= HORIZON + 1))
                hist = np.bincount(times, minlength=HORIZON + 2)
                hits = int(n - hist[-1])
                cdfs[name] = hist[:-1].cumsum() / n
                bands[name] = binomial(n, hits)
                arms[name] = dict(
                    launches=n,
                    hits=hits,
                    timeouts=n - hits,
                    median_including_timeouts=int(
                        np.searchsorted(hist.cumsum(), n / 2)
                    ),
                    by_sweep=hist.tolist(),
                )
        contrasts = {}
        held = []
        for label, mode in ARMS:
            terms = [(key(mode, 1), 1), (key(mode, 0), -1)]
            f, band = evaluate_curve(terms, cdfs, bands)
            contrasts[label] = dict(message_contrast=f[-1], interval_99=band)
            held.extend((k, w * (1 if mode == 9 else -1)) for k, w in terms)
        pure = [
            (key(mode, probe), float(w) * (1 if probe else -1))
            for mode, w in enumerate(WEIGHTS, start=4)
            for probe in (0, 1)
        ]
        h, hb = evaluate_curve(held, cdfs, bands)
        p, pb = evaluate_curve(pure, cdfs, bands)
        discrepancy = float(np.max(np.abs(h - p)))
        allowance = sum(
            abs(w) * math.sqrt(math.log(2 * FAMILY / 0.01) / (2 * len(records[k])))
            for k, w in [*held, *pure]
        )
        assert discrepancy < allowance
        out[detector] = dict(
            arms=arms,
            mixtures=contrasts,
            measured_at_horizon=h[-1],
            measured_interval_99=hb,
            pure_prediction_at_horizon=p[-1],
            prediction_interval_99=pb,
            largest_curve_discrepancy=discrepancy,
            simultaneous_curve_allowance=allowance,
        )
    ids = room["cell_ids"]
    return dict(
        launcher=ids[launcher],
        collar=ids[collar],
        receiver=ids[receiver],
        lengths=[6, 6, 12],
        seam=seam,
        horizon=HORIZON,
        total=sum(map(len, records.values())),
        sha256={k: hashlib.sha256(a.tobytes()).hexdigest() for k, a in records.items()},
        endpoints=out,
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--acquire",
        action="store_true",
        help="Rerun the scheduled services on the enrolled geometry.",
    )
    parser.add_argument(
        "--write",
        action="store_true",
        help="Save a fresh acquisition and its reduction.",
    )
    parser.add_argument("--threads", type=int, default=4)
    args = parser.parse_args()
    if args.write and not args.acquire:
        parser.error("--write requires --acquire")
    params = inputs()
    raw_path = HERE / "independent-probe.npz"
    result_path = HERE / "independent-probe.json"
    with tempfile.TemporaryDirectory() as directory:
        work = Path(directory)
        board = quiet_board(work, params[0], params[1])
        if args.acquire:
            records = acquire(work, args.threads, *params)
    if args.acquire:
        if args.write:
            np.savez_compressed(raw_path, **records)
        else:
            with np.load(raw_path) as prior:
                assert set(records) == set(prior)
                for name, data in records.items():
                    np.testing.assert_array_equal(data, prior[name])
    else:
        with np.load(raw_path) as prior:
            records = {k: prior[k] for k in prior}
    result = reduce(records, *params)
    result["quiet_board_sha256"] = board
    result["design_sha256"] = hashlib.sha256(
        (HERE / "INDEPENDENT_PROBE.md").read_bytes()
    ).hexdigest()
    result = json.loads(
        json.dumps(result), parse_float=lambda v: float(f"{float(v):.10g}")
    )
    if args.write:
        result_path.write_text(json.dumps(result, indent=2) + "\n")
    else:
        assert result == json.loads(result_path.read_text())
    for name, v in result["endpoints"].items():
        print(
            name,
            "probe contrasts",
            v["mixtures"],
            "interaction",
            v["measured_at_horizon"],
            v["measured_interval_99"],
            "forecast",
            v["pure_prediction_at_horizon"],
            "max CDF error",
            v["largest_curve_discrepancy"],
            flush=True,
        )


if __name__ == "__main__":
    main()
