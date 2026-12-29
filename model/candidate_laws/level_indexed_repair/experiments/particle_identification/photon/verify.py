"""Check all registered evidence, then optionally reacquire the native observations."""

import argparse
from hashlib import sha256
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
READERS = (
    ("charged_target/read.py",),
    ("charged_target/converted_pair/read.py",),
    ("charged_target/converted_pair/joint_read.py",),
    ("charged_target/converted_pair/location_read.py",),
    ("charged_target/converted_pair/both_read.py",),
    ("charged_target/converted_pair/free_pair.py",),
    ("charged_target/converted_pair/drive_read.py",),
    ("charged_target/converted_pair/reversed_read.py",),
    ("charged_target/converted_pair/dates_read.py",),
    ("charged_target/converted_pair/phase_read.py",),
    ("charged_target/converted_pair/phase_controls_read.py",),
    ("charged_target/arrival_memory/read.py",),
    ("charged_target/pulse_dates/read.py",),
    ("path_parity/read.py",),
    ("charged_target/recoil_spectrum/read.py",),
    ("charged_target/recoil_spectrum/series_read.py",),
    ("charged_target/recoil_spectrum/chords.py",),
    ("charged_target/recoil_spectrum/traffic/read.py",),
    ("resonance/strobe/read.py",),
    ("charged_target/mark_read.py",),
    ("charged_target/backward_energy/read.py",),
    ("charge_assay/read.py",),
    ("field_release/flight_probe/read.py",),
    ("flight_field_energy/read.py",),
    ("static_response/read.py",),
    ("loss/work/read.py",),
    ("opaque_arm/read.py",),
    ("in_flight_phase/read.py",),
    ("loss/work/frequency/read.py",),
    ("loss/read.py",),
    ("gateways/check.py",),
    ("gateways/actuation/check.py",),
    ("seeded_emission/read.py",),
    ("short_recoil/read.py",),
    ("five_turns/read.py",),
    ("field_release/read.py",),
    ("field_release/current_source/read.py",),
    ("cavity_pressure/read.py",),
    ("resonance/read.py",),
    ("resonance/second/read.py",),
    ("resonance/inquiry/read.py",),
    ("resonance/inquiry/sources/read.py",),
    ("resonance/inquiry/sources/power/power.py",),
    ("resonance/sign/read.py",),
    ("partition_work/read.py",),
    ("gateways/continuation/check.py",),
    ("gateways/continuation/page/read.py",),
    ("gateways/time_bins/check.py",),
    ("phase_pairs/check.py",),
    ("phase_pairs/chamber/compare.py",),
    ("phase_pairs/chamber/loading/check_loading.py",),
    ("phase_pairs/chamber/loading/step/check_step.py",),
    ("phase_pairs/chamber/loading/step/journals/whole.py",),
    ("gateways/frames.py",),
    ("gateways/return_test/check.py",),
    ("gateways/isolated_receiver/read.py",),
    ("gateways/blind.py",),
    ("crossover/read.py",),
    ("exchange/read.py",),
    ("exchange/number/read.py",),
    ("exchange/held.py",),
    ("exchange/memory/score.py",),
    ("exchange/output_clocks/read.py",),
    ("path_delay/score.py",),
    ("routing/read.py",),
    ("recurrence/read.py",),
    ("recurrence/read_interval.py",),
    ("recurrence/which_path/read.py",),
    ("encounter/score.py",),
    ("direction/score.py",),
    ("polarization/score.py",),
    ("capacity/score.py",),
    ("angular_aperture/read.py",),
    ("three_apertures/read.py",),
    ("three_apertures/transverse/read.py",),
    ("three_apertures/transverse/output/read.py",),
    ("angular_aperture/erasure/read.py",),
    ("angular_aperture/work/read.py",),
)
ACQUISITIONS = (
    ("charged_target/acquire.py",),
    ("charged_target/converted_pair/acquire.py",),
    ("charged_target/converted_pair/joint.py",),
    ("charged_target/converted_pair/location.py",),
    ("charged_target/converted_pair/target_report.py",),
    ("charged_target/converted_pair/both.py",),
    ("charged_target/converted_pair/drive.py",),
    ("charged_target/converted_pair/third.py",),
    ("charged_target/converted_pair/reversed_drive.py",),
    ("charged_target/converted_pair/dates.py",),
    ("charged_target/converted_pair/phase.py",),
    ("charged_target/converted_pair/phase_origins.py",),
    ("charged_target/arrival_memory/acquire.py",),
    ("charged_target/pulse_dates/acquire.py",),
    ("path_parity/acquire.py",),
    ("charged_target/recoil_spectrum/acquire.py",),
    ("charged_target/recoil_spectrum/series.py",),
    ("charged_target/recoil_spectrum/traffic/acquire.py",),
    ("resonance/strobe/acquire.py",),
    ("charged_target/mark_acquire.py",),
    ("charge_assay/acquire.py",),
    ("field_release/flight_probe/acquire.py",),
    ("flight_field_energy/acquire.py",),
    ("static_response/acquire.py",),
    ("static_response/small.py",),
    ("loss/work/acquire.py",),
    ("opaque_arm/acquire.py",),
    ("in_flight_phase/acquire.py",),
    ("loss/acquire.py",),
    ("gateways/check.py", "--installed"),
    ("gateways/actuation/replay.py",),
    ("seeded_emission/acquire.py",),
    ("short_recoil/acquire.py",),
    ("five_turns/acquire.py",),
    ("field_release/acquire.py",),
    ("field_release/current_source/acquire.py",),
    ("cavity_pressure/acquire.py",),
    ("resonance/acquire.py",),
    ("resonance/second/acquire.py",),
    ("resonance/inquiry/acquire.py",),
    ("resonance/inquiry/roster.py",),
    ("resonance/inquiry/sources/acquire.py",),
    ("resonance/inquiry/sources/power/power.py", "--acquire"),
    ("resonance/sign/acquire.py",),
    ("partition_work/acquire.py",),
    ("gateways/continuation/trial.py",),
    ("gateways/continuation/page/deliver.py",),
    ("phase_pairs/chamber/loading/measure.py",),
    ("phase_pairs/chamber/loading/step/acquire_step.py",),
    ("phase_pairs/chamber/loading/step/current_step.py",),
    ("gateways/isolated_receiver/acquire.py",),
    ("crossover/native.py",),
    ("exchange/pilot.py",),
    ("exchange/acquire.py",),
    ("exchange/number/acquire.py",),
    ("exchange/held.py", "--acquire"),
    ("exchange/memory/native.py",),
    ("exchange/output_clocks/acquire.py",),
    ("path_delay/acquire.py",),
    ("routing/design.py",),
    ("routing/acquisition.py",),
    ("recurrence/acquire.py",),
    ("recurrence/interval.py",),
    ("recurrence/interval.py", "--held"),
    ("recurrence/which_path/acquire.py",),
    ("recurrence/which_path/acquire.py", "--off-ring"),
    ("encounter/acquire.py",),
    ("direction/run.py",),
    ("direction/analyzer.py",),
    ("direction/whole_prefix.py",),
    ("polarization/calibrate.py",),
    ("polarization/readout.py",),
    ("capacity/check.py",),
    ("angular_aperture/acquire.py",),
    ("three_apertures/measure.py",),
    ("three_apertures/transverse/acquire.py",),
    ("three_apertures/transverse/output/acquire.py",),
    ("three_apertures/transverse/output/signed/late/acquire.py",),
    ("three_apertures/measure.py", "--radius", "16"),
    ("angular_aperture/erasure/native.py",),
    ("angular_aperture/work/acquire.py",),
    ("angular_aperture/work/cadence.py",),
)


def run(jobs, python_args):
    for script, *options in jobs:
        print("Checking", script, *options, flush=True)
        subprocess.run(
            [sys.executable, *python_args, str(HERE / script), *options], check=True
        )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--native", action="store_true", help="also rerun the C-law acquisitions"
    )
    args = parser.parse_args()
    for row in (HERE / "records.sha256").read_text().splitlines():
        digest, filename = row.split("  ", 1)
        if sha256((HERE / filename).read_bytes()).hexdigest() != digest:
            raise ValueError(f"Changed registered record: {filename}")
    run(READERS, ["-I", "-S", "-B"])
    # The published signed-return solver uses NumPy to match the bilateral books.
    run(
        (
            ("three_apertures/transverse/output/signed/check.py",),
            ("three_apertures/transverse/output/signed/late/read.py",),
        ),
        ["-I", "-B"],
    )
    if args.native:
        run(ACQUISITIONS, ["-B"])
    print("Registered photon records verified.")
