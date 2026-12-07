"""Join first-receipt journals to the preselected beacon's seven clocked launches."""

import argparse
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
import struct

from ..measure import STOP, registered, sphere_prefix
from ....row_26.guard_reconstruction.sphere_transfer import DEFAULT
from .....runs.verify_slice_journal import require

HERE = Path(__file__).resolve().parent
ECHO_SHA = "657dda9a378dc350ea17123a28323dc144eb6e47ff68b8bba32cce6d9fad0cd6"


def slice_prefix(archive, manifest, receiver):
    stem = "api/level202-r3000/"
    index = json.loads(registered(archive, manifest, stem + "versions.json"))
    entry = stem + "version-entries.bin"
    require(
        index["observer"] == receiver
        and index["entry_bytes"] == 9
        and index["entries_sha256"] == manifest["files"][entry]["sha256"]
        and index["original_archive_sha256"]
        == manifest["files"][manifest["journal"]]["sha256"],
        "Changed reporter or journal index",
    )
    spans = index["offsets"]
    size = 9 * spans[STOP + 1]
    with (archive / entry).open("rb") as stream:
        data = stream.read(size)
    require(len(data) == size, "Incomplete central prefix")
    result = {}
    for version in range(STOP + 1):
        for origin, code in struct.iter_unpack(
            "<QB", data[9 * spans[version] : 9 * spans[version + 1]]
        ):
            require(origin not in result, "Repeated origin")
            result[origin] = (version, *divmod(code, 4))
    return result


def measure(archive):
    raw = (HERE.parent / "results.json").read_bytes()
    require(sha256(raw).hexdigest() == ECHO_SHA, "Independent clock receipt changed")
    clocks = json.loads(raw)
    panels = {}
    for name, clock in clocks["runs"].items():
        raw_manifest = (archive / name / "manifest.json").read_bytes()
        require(
            sha256(raw_manifest).hexdigest() == clock["manifest_sha256"],
            "Run manifest differs",
        )
        manifest = json.loads(raw_manifest)
        require(manifest["release"] == clocks["release"], "Different law release")
        facts = (
            sphere_prefix(archive, manifest)
            if name == "level13"
            else slice_prefix(archive, manifest, clock["receiver"])
        )
        slot = clocks["preselected_gateway"]
        (route,) = [r for r in clock["routes"] if r["slot"] == slot]
        require(
            len(facts) == clock["measured_prefix_origins"]
            and sum(s == slot for _, s, _ in facts.values())
            == route["incoming_native_facts"],
            "Clock and journal reconstructions count different origin records",
        )
        panels_by_duty = clock["phase_reductions"]
        (double,) = [p for p in panels_by_duty if p["pulses_per_appointment"] == 2]
        rows = []
        for i, (emit, read, returned) in enumerate(route["challenges"]):
            require(
                read == emit + 1 and returned == read + 1,
                "Prompt service control differs",
            )
            # At the launch, the receiver has read this beacon's previous snapshot.
            require(
                any(v == emit and s == slot for v, s, _ in facts.values()),
                "Launch has no contemporaneous snapshot from this supplier",
            )
            before = [(v, s) for v, s, _ in facts.values() if v <= emit]
            rows.append(
                dict(
                    launch=emit,
                    cited_beacon_snapshot=emit - 1,
                    beacon_read=read,
                    central_return=returned,
                    confirmed_common_min=sum(s == slot for _, s in before),
                    possible_common_max=len(before),
                    measured_round_trip_radians_double_hand=double[
                        "flight_durations_radians"
                    ][i],
                )
            )
        count_ratio = Fraction(
            rows[-1]["confirmed_common_min"], rows[0]["possible_common_max"]
        )
        require(count_ratio > 1, "Overlap growth unresolved")
        upper = 1 + double["relative_scale_growth_upper"]
        prediction = float(count_ratio) ** (1 / 3)
        require(prediction > upper, "Constant-density joint reading still compatible")
        canonical = b"".join(
            struct.pack("<QIBB", key, *facts[key]) for key in sorted(facts)
        )
        panels[name] = dict(
            receiver=clock["receiver"],
            beacon=route["beacon"],
            slot=slot,
            manifest_sha256=clock["manifest_sha256"],
            journal_prefix_canonical_sha256=sha256(canonical).hexdigest(),
            seven_launches=rows,
            minimum_final_to_initial_count=str(count_ratio),
            minimum_scale_ratio_for_constant_density=prediction,
            maximum_scale_ratio_on_expanding_vacuum_clock_arm=upper,
            minimum_final_to_initial_density_if_spatial_shape_fixed=float(count_ratio)
            / upper**3,
        )
    return dict(
        release=clocks["release"],
        clock_receipt_sha256=ECHO_SHA,
        confidence_for_clock_arm=clocks["joint_confidence"],
        panels=panels,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, default=DEFAULT)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    output = json.dumps(measure(args.archive), indent=2, allow_nan=False) + "\n"
    path = HERE / "readings.json"
    if args.write:
        path.write_text(output)
    else:
        require(path.read_text() == output, "Joined records differ")
    print("Verified seven native journal and clock comparisons on each level.")
