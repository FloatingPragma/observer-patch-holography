"""Check the evidence files and run the microscopic notebook readers."""

from hashlib import sha256
from pathlib import Path
import re
import subprocess
import sys

HERE = Path(__file__).resolve().parent


SIGNED_RETURN = "../experiments/particle_identification/joint/exit_charge/return_clock"


def run():
    rows = re.findall(r"^\| (\d{2}) ·", (HERE / "README.md").read_text(), re.M)
    assert rows == [f"{n:02}" for n in range(1, 32)]
    for entry in (HERE / "MANIFEST.sha256").read_text().splitlines():
        digest, filename = entry.split("  ", 1)
        assert sha256((HERE / filename).read_bytes()).hexdigest() == digest, filename
    for script in (
        "../experiments/collective_current/phase_transport/half_rate/read.py",
        "charge/check_halves.py",
        "charge/reversed_work/read.py",
        "charge/reversed_work/source_donors/read.py",
        "charge/reversed_work/crossed_catch/read.py",
        "charge/three_arm/read.py",
        "charge/three_arm/separation/read.py",
        "../experiments/outer_binding/source_rank/one_turn/cards.py",
        "../experiments/particle_identification/photon/recurrence/mutual_dates/cards.py",
        "../experiments/particle_identification/pair_capture_work/central_source/recurring/read.py",
        "../experiments/particle_identification/pair_capture_work/central_source/recurring/work_balance/cards.py",
        "charge/three_arm/relative_setting/read.py",
        "charge/determinant_sweep/check.py",
        "charge/determinant_sweep/weak_frame/check.py",
        "charge/determinant_sweep/screen_survey/cards.py",
        "charge/determinant_sweep/screen_survey/pair_phase.py",
        "charge/determinant_sweep/screen_survey/reporter/read.py",
        "charge/determinant_sweep/screen_survey/double_pass/read.py",
        "charge/determinant_sweep/screen_survey/phase_scan/check.py",
        "charge/determinant_sweep/screen_survey/phase_scan/detector.py",
        "charge/determinant_sweep/screen_survey/determinant/read.py",
        "charge/determinant_sweep/screen_survey/pair_counter/cards.py",
        "charge/determinant_sweep/screen_survey/determinant/which_path/cards.py",
        "charge/returned_commands/interference/two_copies/read.py",
        "../experiments/particle_identification/photon/static_response/mass_support/charged_probe/packet/portable_reading/read.py",
        "../experiments/particle_identification/photon/static_response/mass_support/charged_probe/packet/portable_reading/bank_test/read.py",
        "../experiments/particle_identification/photon/static_response/mass_support/charged_probe/packet/portable_reading/probe/read.py",
        "../experiments/particle_identification/photon/static_response/mass_support/charged_probe/packet/portable_reading/probe/cards.py",
        "charge/determinant_sweep/screen_survey/return_meter/read.py",
        "charge/determinant_sweep/adjoint/read.py",
        "pair_release/read.py",
        "pair_release/transient_work/read.py",
        "../experiments/particle_identification/photon/static_response/mass_support/one_grant/second_release/cards.py",
        "charge/single_parent_preparation/cards.py",
        "charge/single_parent_preparation/pair_totals/read.py",
        "charge/returned_commands/cards.py",
        "charge/returned_commands/interference/read.py",
        "../experiments/energy_closure/source_ratio/read.py",
        "charge/returned_commands/controls.py",
        "../experiments/outer_binding/guide_modes/cards.py",
        "../experiments/outer_binding/guide_modes/timed/read.py",
        "../experiments/outer_binding/local_work/read.py",
        "../experiments/outer_binding/local_work/remote_counts/read.py",
        "../experiments/particle_identification/photon/static_response/six_ranges/echo_calibration/read.py",
        "../experiments/particle_identification/photon/static_response/six_ranges/echo_calibration/circuits.py",
        "../experiments/particle_identification/photon/static_response/six_ranges/echo_calibration/matched_work.py",
        "../experiments/particle_identification/photon/static_response/six_ranges/echo_calibration/clock_bridge.py",
        "../experiments/particle_identification/energy/rest_pair/optical_x/neutral_catch/paired_outlets.py",
        "../experiments/particle_identification/photon/static_response/six_ranges/geometry.py",
        "../experiments/particle_identification/photon/static_response/six_ranges/work_ruler/read.py",
        "../experiments/particle_identification/photon/static_response/six_ranges/work_ruler/batch_control/read.py",
        "../experiments/particle_identification/energy/rest_pair/optical_x/neutral_catch/read.py",
        "../experiments/particle_identification/energy/rest_pair/optical_x/neutral_catch/cards.py",
        "../experiments/particle_identification/energy/recoil/shared_motion_reading/read.py",
        "../experiments/particle_identification/photon/static_response/mass_support/one_grant/three_clocks/return_query/cards.py",
        "../experiments/particle_identification/photon/static_response/mass_support/one_grant/reflection/cards.py",
        "../experiments/particle_identification/photon/static_response/mass_support/one_grant/three_clocks/cards.py",
        "../experiments/energy_closure/work_spectrum/separation/cards.py",
        "../experiments/particle_identification/pair_capture_work/central_source/recurring/separation_work/read.py",
        "../experiments/particle_identification/photon/static_response/return_spectrum/independent_clock/spatial_work/cards.py",
        "charge/coverage/central/check.py",
        "charge/donors.py",
        "charge/coverage/exchanged_sources/cards.py",
        "free_flight/verify.py",
        "chamber/verify.py",
        "../experiments/energy_closure/free_modes/cards.py",
        "../experiments/energy_closure/work_spectrum/cards.py",
        "../experiments/outer_binding/source_rank/cards.py",
        "../experiments/energy_closure/free_modes/phase_drift/cards.py",
        "../experiments/particle_identification/pair_capture_work/central_source/read.py",
        "../experiments/particle_identification/propagation/ordinary_front/single_issue/unprepared/concurrent_clock/spatial_response/cards.py",
        "../experiments/particle_identification/families/face_returns/bounded_charge/unforced/returns/boundary_drive/reciprocal_work/half_unit/read.py",
        "../experiments/particle_identification/families/face_returns/bounded_charge/unforced/returns/boundary_drive/reciprocal_work/half_unit/lower_bound.py",
        "../experiments/particle_identification/families/face_returns/bounded_charge/unforced/returns/boundary_drive/reciprocal_work/half_unit/working_circuit/certificate.py",
        "../experiments/particle_identification/families/face_returns/bounded_charge/unforced/returns/boundary_drive/reciprocal_work/half_unit/boundary_survey/read.py",
        "../experiments/particle_identification/families/face_returns/bounded_charge/unforced/returns/boundary_drive/reciprocal_work/half_unit/boundary_survey/outlet_contrasts.py",
        "chamber/line_weights/read.py",
        "chamber/line_weights/certificate.py",
        "chamber/line_weights/pulsed/read.py",
        "chamber/line_weights/pulsed/spatial_tag/read.py",
        "chamber/line_weights/pulsed/spatial_tag/mixture_bounds.py",
        "collection/verify.py",
        "annihilation/quiet/read.py",
        "annihilation/quiet/time_gate.py",
        "annihilation/threshold/replay.py",
        "annihilation/radiation_work/cards.py",
        "annihilation/radiation_work/assignments/cards.py",
        "annihilation/radiation_work/late_report/cards.py",
        "annihilation/radiation_work/late_report/one_rail/read.py",
        "annihilation/radiation_work/late_report/source_work/clock_bridge/cards.py",
        "annihilation/radiation_work/late_report/source_work/clock_bridge/peer_period/cards.py",
        "charge_profile/terminal_work/replay.py",
        "meson_comparison/read.py",
        f"{SIGNED_RETURN}/continuing_calibration/read.py",
        f"{SIGNED_RETURN}/continuing_calibration/forecast.py",
        f"{SIGNED_RETURN}/sign_preparation/read.py",
        f"{SIGNED_RETURN}/field_reversal/read.py",
        f"{SIGNED_RETURN}/field_reversal/read_trigger.py",
        f"{SIGNED_RETURN}/field_reversal/common_receiver/read.py",
        f"{SIGNED_RETURN}/delay_bracket/read.py",
        f"{SIGNED_RETURN}/delay_bracket/outer_read.py",
        f"{SIGNED_RETURN}/delay_bracket/roundtrips.py",
        f"{SIGNED_RETURN}/replay/cards.py",
        f"{SIGNED_RETURN}/two_products/triangle/guide_response/cards.py",
        "../experiments/particle_identification/photon/static_response/target_work/cards.py",
        "../experiments/particle_identification/photon/static_response/target_work/paired_releases/repeated_source/cards.py",
        "../experiments/particle_identification/photon/static_response/target_work/paired_releases/repeated_source/single_shot/read.py",
        "../experiments/particle_identification/photon/static_response/target_work/paired_releases/repeated_source/calibration/cards.py",
        "../experiments/particle_identification/photon/static_response/target_work/paired_releases/repeated_source/single_shot/restored_work/read.py",
        "../experiments/particle_identification/photon/polarization/herald/read.py",
        "../experiments/particle_identification/photon/static_response/target_work/paired_releases/two_branches/heralded_work/cards.py",
        "../experiments/particle_identification/families/face_returns/bounded_charge/unforced/returns/boundary_drive/reciprocal_work/read.py",
        "../experiments/particle_identification/families/face_returns/bounded_charge/unforced/returns/boundary_drive/reciprocal_work/after_collection/read.py",
        "spin_order/charge_turns/cards.py",
        "spin_order/charge_turns/ordered_guides/read.py",
        "spin_order/charge_turns/two_apertures/orbit/enclosed/read.py",
    ):
        subprocess.run([sys.executable, "-I", "-B", str(HERE / script)], check=True)
    print("31 observer comparisons checked, including funding assignments, late observers and vertex controls")


if __name__ == "__main__":
    run()
