"""Replay the Level 202 particle comparisons and the Level 0 outlet control."""

import argparse
from pathlib import Path
import subprocess
import sys


HERE = Path(__file__).resolve().parent
READERS = (
    "charge/read.py",
    "charge/vacancy_motion/read.py",
    "charge/vacancy_motion/signed/read.py",
    "charge/buried_target/read.py",
    "families/rest_clock/read.py",
    "charge/flux_phase/read.py",
    "charge/flux_phase/moment.py",
    "charge/electric_parity.py",
    "joint/scale.py",
    "joint/charge_resonance/read.py",
    "joint/weak_weights/central.py",
    "joint/weak_weights/ladder.py",
    "joint/weak_weights/lepton.py",
    "joint/weak_weights/source_witness.py",
    "joint/weak_weights/installed.py",
    "joint/weak_weights/gate_test/read.py",
    "joint/weak_weights/late_choice/read.py",
    "matter/exchange/multiplicity/check.py",
    "joint/bearings.py",
    "joint/resident/check.py",
    "joint/junction/check.py",
    "joint/junction/target.py",
    "joint/junction/transport/check.py",
    "joint/junction/probe/check.py",
    "joint/rest_transfer/read.py",
    "joint/rest_transfer/witness.py",
    "joint/rest_transfer/order_page/score.py",
    "joint/rest_transfer/crossed/read.py",
    "joint/recurring_charge/read.py",
    "joint/recoil_direction/read.py",
    "joint/recoil_direction/same_meter/read.py",
    "joint/pair_line/read.py",
    "joint/pair_line/ring/read.py",
    "joint/pair_line/sign_selection/read.py",
    "joint/pair_line/kinematics.py",
    "joint/pair_line/two_angles.py",
    "families/production/count.py",
    "joint/frequency/read.py",
    "joint/frequency/clocks/check.py",
    "families/lines/read.py",
    "families/lines/moments.py",
    "families/lines/identity/check.py",
    "families/lines/offsets/read.py",
    "families/lines/offsets/gaps.py",
    "charge/neighbourhood/check.py",
    "charge/circulation/check.py",
    "charge/transfer/check.py",
    "charge/transfer/second/score.py",
    "charge/transfer/second/extension/check.py",
    "charge/transfer/second/echo/score_echo.py",
    "charge/transfer/second/reversal/score_reversal.py",
    "charge/transfer/second/copies/survey.py",
    "charge/circulation/repetition/check.py",
    "charge/circulation/late/check.py",
    "charge/circulation/late/depth/verify_tiles.py",
    "charge/read_turn.py",
    "charge/dates.py",
    "charge/return/returns.py",
    "charge/return/held.py",
    "charge/return/local.py",
    "charge/return/price/read.py",
    "charge/return/price/doors/score.py",
    "charge/return/price/doors/clock.py",
    "charge/loop/routes.py",
    "charge/loop/separate.py",
    "charge/loop/readback/score.py",
    "charge/loop/local/check.py",
    "charge/loop/local/clock.py",
    "matter/neutral_pair/read.py",
    "matter/signed/field/reversed_bond/check.py",
    "matter/signed/repeated_incidence/check.py",
    "matter/signed/repeated_incidence/closed_leads/read.py",
    "matter/signed/repeated_incidence/matched_probe/check.py",
    "matter/signed/repeated_incidence/matched_probe/neutral_sources/read.py",
    "matter/signed/repeated_incidence/matched_probe/range_reading/read.py",
    "matter/signed/repeated_incidence/matched_probe/range_reading/read_marks.py",
    "matter/signed/repeated_incidence/matched_probe/range_reading/fixed_probe/read.py",
    "matter/spin/turn_aperture/read.py",
    "families/check.py",
    "families/first_credit/check.py",
    "families/face.py",
    "families/turns.py",
    "families/flags/read.py",
    "families/flags/spectrum.py",
    "families/flags/label.py",
    "families/pairs/report.py",
    "families/pairs/work/read.py",
    "families/pairs/work/read_transfer.py",
    "families/capture_clock/check.py",
    "families/flags/aliases.py",
    "outlets/outlets.py",
    "outlets/three_captures/read.py",
    "outlets/three_captures/hidden/read.py",
    "outlets/active/read.py",
    "outlets/active/one.py",
    "outlets/full/check.py",
    "ordinary/independent/check.py",
    "duration/check.py",
    "duration/intervals.py",
    "propagation/read.py",
    "matter/spin/check.py",
    "matter/spin/signed_order/read.py",
    "matter/lineage/check.py",
)
ACQUISITIONS = (
    "charge/ternary.py",
    "charge/vacancy_motion/acquire.py",
    "charge/vacancy_motion/signed/acquire.py",
    "charge/buried_target/acquire.py",
    "families/rest_clock/acquire.py",
    "joint/junction/acquisition.py",
    "joint/charge_resonance/acquire.py",
    "joint/junction/probe/acquisition.py",
    "joint/rest_transfer/acquire.py",
    "joint/rest_transfer/order_page/acquire.py",
    "joint/rest_transfer/crossed/acquire.py",
    "joint/recurring_charge/acquire.py",
    "joint/recoil_direction/acquire.py",
    "joint/recoil_direction/same_meter/acquire.py",
    "joint/pair_line/acquire.py",
    "joint/pair_line/ring/acquire.py",
    "joint/pair_line/sign_selection/acquire.py",
    "joint/weak_weights/gate_test/acquire.py",
    "joint/weak_weights/late_choice/acquire.py",
    "joint/frequency/acquire.py",
    "charge/circulation/trial.py",
    "charge/transfer/acquire.py",
    "charge/transfer/second/run.py",
    "charge/transfer/second/echo/run_echo.py",
    "charge/transfer/second/reversal/run_reversal.py",
    "charge/transfer/second/copies/probe.py",
    "charge/circulation/repetition/probe.py",
    "charge/circulation/late/acquire_echo.py",
    "charge/circulation/late/depth/move.py",
    "charge/acquire.py",
    "charge/bystanders.py",
    "charge/turn.py",
    "charge/depth.py",
    "charge/return/run.py",
    "charge/return/price/price.py",
    "charge/return/price/doors/native.py",
    "charge/loop/native.py",
    "charge/loop/readback/collect.py",
    "charge/loop/local/priority.py",
    "charge/loop/local/early.py",
    "matter/neutral_pair/acquire.py",
    "matter/signed/field/reversed_bond/acquire.py",
    "matter/signed/repeated_incidence/acquire.py",
    "matter/signed/repeated_incidence/closed_leads/acquire.py",
    "matter/signed/repeated_incidence/matched_probe/acquire.py",
    "matter/signed/repeated_incidence/matched_probe/neutral_sources/acquire.py",
    "matter/signed/repeated_incidence/matched_probe/range_reading/acquire.py",
    "matter/signed/repeated_incidence/matched_probe/range_reading/marked.py",
    "matter/signed/repeated_incidence/matched_probe/range_reading/fixed_probe/acquire.py",
    "matter/signed/repeated_incidence/matched_probe/range_reading/fixed_probe/echo.py",
    "matter/spin/turn_aperture/measure.py",
    "matter/spin/signed_order/measure.py",
    "ordinary/measure.py",
    "ordinary/decoder.py",
    "ordinary/signed.py",
    "outlets/full/run.py",
    "outlets/three_captures/acquire.py",
    "outlets/three_captures/hidden/acquire.py",
    "outlets/active/acquire.py",
    "propagation/run.py",
    "propagation/aperture.py",
    "families/flags/acquire.py",
    "families/lines/offsets/measure.py",
    "families/pairs/flights.py",
    "families/pairs/meter.py",
    "families/pairs/calibrate.py",
    "families/pairs/hexagon.py",
    "families/pairs/levels.py",
    "families/pairs/work/inventory.py",
    "families/pairs/work/transfer.py",
    "families/capture_clock/acquire.py",
    "families/capture_clock/echo.py",
)
OPTIONAL_ACQUISITIONS = (
    ("families/pairs/work/signed_pilots.py",),
    ("matter/aperture_clock/check.py",),
    ("propagation/trap/check.py",),
    ("propagation/marker_gates/check.py",),
    ("matter/exchange/check.py",),
    ("matter/exchange/saturation.py",),
    ("matter/signed/motion/study.py",),
    ("matter/signed/field/experiment.py",),
    ("matter/signed/field/experiment.py", "--capped"),
    ("matter/signed/field/paired.py",),
)


def replay(script, *options):
    path = HERE / script
    print("Checking", script, *options, flush=True)
    process = subprocess.run(
        [sys.executable, "-B", path.name, *options],
        cwd=path.parent,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
    )
    if process.returncode:
        sys.exit(process.stdout or f"{script} exited with status {process.returncode}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--native", action="store_true", help="repeat all acquisitions")
    native = parser.parse_args().native
    for reader in READERS:
        replay(reader)
    # This small native replay also checks the held sixth passage against its archive.
    replay("families/flags/repeat.py")
    for job in OPTIONAL_ACQUISITIONS:
        replay(*job, *(["--acquire"] if native else []))
    if native:
        for script in ACQUISITIONS:
            replay(script)
        replay("families/capture_clock/acquire.py", "--isolated")
        replay("joint/rest_transfer/order_page/acquire.py", "--free")
        replay("families/capture_clock/echo.py", "--switch")
        replay("charge/return/run.py", "--held")
        replay("charge/loop/native.py", "--within")
    for suite in ("energy/verify.py", "photon/verify.py"):
        replay(suite, *(["--native"] if native else []))
    print("Verified the particle identification experiments.")
