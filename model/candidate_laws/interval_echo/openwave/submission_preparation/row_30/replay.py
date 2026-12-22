"""Replay the local Row 30 review without sourcing a prospective draw."""

import argparse
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction
from hashlib import sha256
import json
from math import acos, asin, atan2, pi, sqrt
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory


PACKET = Path(__file__).resolve().parent
DEFAULT_RER = PACKET.parents[1] / "reverse-engineering-reality"
OPENWAVE = Path("model/candidate_laws/interval_echo/openwave")
CONFIRMATION = OPENWAVE / "submission/row_30_confirmation"
SOURCE_LAUNCHER = OPENWAVE / "row_30_collective/confirmation/run.py"
SINGLE_THREAD = dict.fromkeys(
    ("OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "OMP_NUM_THREADS"), "1"
)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def read(path):
    return json.loads(path.read_text(encoding="utf-8"))


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def check_manifest(base, entries):
    for relative, expected in entries.items():
        require(digest(base / relative) == expected, f"Digest differs for {relative}")


def command(args, cwd, expectation=0, env=None):
    result = subprocess.run(args, cwd=cwd, env=env, check=False)
    require(
        result.returncode == expectation,
        f"Expected {expectation}, received {result.returncode} from {args}",
    )


def validate_archived_gate(rer, archived):
    release = read(rer / archived["package_path"] / "validation.json")
    require(release["status"] == archived["decision"], "Archived verdict differs")
    boards = release["boards"]
    require(
        all(row["spatial"]["records_complete"] for row in boards),
        "Incomplete record mistaken for a scientific verdict",
    )
    require(
        sum(len(row["counts"]["files"]) for row in boards) == archived["count_arrays"]
        and all(
            len(row["counts"]["files"]) == row["counts"]["expected"] for row in boards
        ),
        "Archived count array inventory differs",
    )
    require(
        [row["status"] for row in boards] == archived["board_verdicts"],
        "Per-board verdict differs",
    )
    for row in boards:
        spatial = row["spatial"]
        require(
            (spatial["candidate_q"] < spatial["quadratic_cutoff"])
            == spatial["profile_pass"],
            "Archived spatial gate does not agree with its record",
        )
        require(
            spatial["launch_label_q"] > spatial["quadratic_cutoff"],
            "Archived launch-label foil did not fail",
        )
    print(
        f"{archived['version']}: {release['status']}, {archived['count_arrays']} arrays, "
        f"board verdicts {[row['status'] for row in boards]}",
        flush=True,
    )


def validate_wall_secants(rer):
    record = read(rer / OPENWAVE / "row_30_native_wall/low_wave_secants.json")
    for label in ("lowest_line_on_each_prefix", "three_lowest_lines_on_eight_dimers"):
        a, b, c = (
            (list(map(Fraction, box["wave_number_squared"])),
             list(map(Fraction, box["frequency_squared"])))
            for box in record[label]["record_boxes"]
        )
        first_gap = b[0][1] - a[0][0]
        second_gap = c[0][0] - b[0][1]
        require(first_gap > 0 and second_gap > 0, f"Invalid secant domain for {label}")
        required = (b[1][0] - a[1][1]) / first_gap
        allowed = (c[1][1] - b[1][0]) / second_gap
        require(required > allowed, f"The outward boxes permit a common line for {label}")
        print(f"{label}: disjoint squared-speed constraints, interval gap {float(required - allowed):.6g}.")


def signed(bank, length, shots):
    require(
        len(bank) == length and all(type(k) is int and k >= 0 for k in bank)
        and sum(bank) == shots,
        "Incomplete positive, negative and refusal record",
    )
    return (bank[0] - bank[1]) / (bank[0] + bank[1])


def angle(bank, length, shots):
    x, y = (signed(row, length, shots) for row in bank)
    return atan2(y, x)


def rate(holds, length, shots):
    previous = None
    for hold in holds:
        t = hold["t"]
        phase = angle(hold["counts"], length, shots)
        if previous is not None:
            phase += round((previous * t - phase) / (2 * pi)) * (2 * pi)
        previous = phase / t
    return previous


def validate_long_wave(rer):
    path = rer / OPENWAVE / "row_30_native_wall"
    tapes = read(path / "long_wave.json")
    certificate = read(path / "length_bound.json")
    require(
        tapes["protocol_sha256"] == digest(path / "LONG_WAVE_PROTOCOL.md"),
        "Count banks differ from the stated protocol",
    )
    shots, bench = tapes["bank_originals"], tapes["bench"]
    require(shots == 2**42, "Wrong long-wave original-start denominator")
    clock = rate(bench["clock"]["count_banks"], 3, shots)
    transfer = bench["isolated_transfer_counts"]
    signed(transfer, 2, shots)
    hop = asin(sqrt(transfer[0] / shots)) / clock
    unlike = 32 * angle(bench["isolated_unlike_xy"], 3, shots) / clock
    for point, (lo, hi) in (
        (clock, bench["clock"]["phase_frequency_interval"]),
        (hop, bench["exchange_interval"]),
        (unlike, bench["unlike_interval"]),
    ):
        require(0 < lo <= point <= hi, "Independent native-contact calibration fails")
    require([p["dimers"] for p in tapes["runs"]] == [18, 20], "Missing long guide")
    clock_lo, clock_hi = bench["clock"]["phase_frequency_interval"]
    for panel, proof in zip(tapes["runs"], certificate["runs"], strict=True):
        n, structure = panel["dimers"], proof["physical_structure"]
        require(
            n == structure["dimers"]
            and panel["physical_route"] == structure["ports_with_parked_endpoints"]
            and len(panel["lines"]) == 3,
            "Declared finite-size correction uses a different physical guide",
        )
        k_end = w_end = 0
        for line, item in zip(panel["lines"], proof["low_lines"], strict=True):
            w = rate(line["clock_counts"], 4, shots) / clock
            fringe = 0.0
            for bank in line["spatial_counts"]:
                signed(bank, 6, shots)
                fringe += (bank[0] - bank[1]) / (2 * sum(bank[:3]))
            k = pi - acos(fringe)
            k_lo, k_hi = line["decoded"]["wave_number"]
            w_lo, w_hi = line["decoded"]["frequency_clock_units"]
            k_cert_lo, k_cert_hi = map(float, item["wave_number"])
            f_cert_lo, f_cert_hi = map(float, item["frequency"])
            require(
                k_end < k_lo <= k <= k_hi <= 0.50 and w_end < w_lo <= w <= w_hi
                and k_lo <= k_cert_lo <= k_cert_hi <= k_hi
                and w_lo <= f_cert_lo / clock_hi <= f_cert_hi / clock_lo <= w_hi,
                "Independent clock and spatial records fail to resolve the certified lines",
            )
            k_end, w_end = k_hi, w_hi
            end_shift = float(item["boundary_correction"][1])
            beyond = max(map(abs, map(float, item["beyond_second_order"])))
            kg = float(item["frequency_squared_error_upper"])
            require(
                0 <= end_shift <= 0.0005526 and beyond < 0.0001845
                and (end_shift + beyond) / clock_lo < 0.000738
                and 0 <= kg / clock_lo**2 < 0.170,
                "The correction certificate exceeds its stated finite comparison bound",
            )
            print(f"{n} dimers: k={k:.8f}, frequency={w:.8f}, certified end shift <= {end_shift:.8f}.")


def frozen_replay(rer, python, archived):
    location = rer / archived["package_path"]
    declared = read(location / "PACKAGE.json")
    require(declared["source_commit"] == archived["source"], "Source pin mismatch")
    env = os.environ | SINGLE_THREAD
    with TemporaryDirectory(prefix=f"ow30-{archived['version']}-") as temporary:
        scratch = Path(temporary)
        clone = scratch / "source"
        release = scratch / "validation"
        command(
            ["git", "clone", "--quiet", "--shared", "--no-checkout", rer, clone],
            scratch,
        )
        command(
            [
                "git",
                "fetch",
                "--quiet",
                location / "SOURCE.bundle",
                declared["source_ref"],
            ],
            clone,
        )
        command(
            [
                "git",
                "sparse-checkout",
                "set",
                OPENWAVE,
                "model/candidate_laws/contrast_memory_spherical_v1",
                "model/executable_model",
            ],
            clone,
        )
        command(["git", "checkout", "--quiet", "--detach", "FETCH_HEAD"], clone)
        actual = subprocess.check_output(
            ["git", "rev-parse", "HEAD"], cwd=clone, text=True
        ).strip()
        require(
            actual == archived["source"], "Frozen bundle checked out a different source"
        )
        run = [python, "-I", "-B", clone / SOURCE_LAUNCHER]
        command([*run, "check-sources"], clone, env=env)
        for stage in ("acquire", "replay"):
            command(
                [*run, stage, "--mode", "validation", "--release", release],
                clone,
                expectation=archived["exit_code"],
                env=env,
            )
        require(
            (release / "manifest.json").read_bytes()
            == (location / "validation.json").read_bytes(),
            f"{archived['version']} validation manifest differs from the archive",
        )
        arrays = len(list(release.rglob("*.npy")))
        require(
            arrays == archived["count_arrays"], "Wrong number of regenerated arrays"
        )
        print(
            f"{archived['version']}: byte-identical validation manifest after "
            f"reacquisition and raw-record replay, expected exit {archived['exit_code']}",
            flush=True,
        )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rer", type=Path, default=DEFAULT_RER)
    parser.add_argument(
        "--full",
        action="store_true",
        help="Reacquire both archived validation cohorts and replay additional raw records",
    )
    parser.add_argument(
        "--python",
        type=Path,
        help="Pinned RER Python for --full, default RER/.venv/bin/python",
    )
    args = parser.parse_args()
    rer = args.rer.resolve()
    listed = (
        line.split("  ", maxsplit=1)
        for line in (PACKET / "MANIFEST.sha256").read_text().splitlines()
    )
    check_manifest(PACKET, {name: check for check, name in listed})
    command([sys.executable, "-I", "-B", "-W", "error", PACKET / "headline.py"], PACKET)
    receipt = read(PACKET / "RECEIPT.json")
    # Two explanatory notes now document further experiments. Their original,
    # hash-bound versions accompany the historical receipt. All executable
    # and numerical inputs come directly from the requested source checkout.
    frozen_notes = PACKET / "source_refs"
    for name, expected in receipt["inputs_sha256"].items():
        source = (frozen_notes if name.endswith(".md") and (frozen_notes / name).is_file() else rer)
        require(digest(source / name) == expected, f"Historical input differs for {name}")
    validate_wall_secants(rer)
    validate_long_wave(rer)
    native = "model.candidate_laws.interval_echo.openwave.row_30_native_wall"
    command([sys.executable, "-B", "-m", f"{native}.mobile_control_audit"], rer)
    cohorts = receipt["validation_replays"]
    for archived in cohorts:
        validate_archived_gate(rer, archived)
    command([sys.executable, "-B", CONFIRMATION / "headline.py"], rer)
    command(
        [sys.executable, "-B", "openwave/interval_echo/preparation/row_30/check.py"],
        rer,
    )
    if args.full:
        # Preserve the virtual environment launcher symlink and Python prefix.
        python = args.python.absolute() if args.python else rer / ".venv/bin/python"
        require(python.is_file(), "The pinned RER Python is required for raw replay")
        with ThreadPoolExecutor(max_workers=2) as pool:
            futures = [
                pool.submit(frozen_replay, rer, python, cohort) for cohort in cohorts
            ]
            for result in futures:
                result.result()
        env = os.environ | SINGLE_THREAD
        for module in ("read_records", "band_bound", "long_wave", "length_bound_bulk", "mobile_control"):
            command(
                [python, "-B", "-W", "error", "-m", f"{native}.{module}"], rer, env=env
            )
        command(
            [python, "-B", "-W", "error", "-m", f"{native}.low_wave_secants", "--check"],
            rer, env=env,
        )
        for action in ("--check", "--audit-source", "--audit-gate"):
            command([python, "-B", "-W", "error", "-m", f"{native}.clocked_guard.read", action], rer, env=env)
        command([python, "-B", "-W", "error", "-m", f"{native}.clocked_guard.refinement"], rer, env=env)
        command([python, "-B", "-W", "error", "-m", f"{native}.clocked_guard.prism_readout_audit"], rer, env=env)
        for args_for_prism in ([], ["--audit-source"]):
            command([python, "-B", "-W", "error", "-m", f"{native}.clocked_guard.prism_readout", *args_for_prism], rer, env=env)
    print(
        "Local reviewer replay complete. Official M10.4 status is unchanged; Row 30 is on HOLD."
    )


if __name__ == "__main__":
    main()
