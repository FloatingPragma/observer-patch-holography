"""Replay the complete Mamenas–Visser particle measurement catalogue."""
import argparse
import subprocess
import sys

from . import STUDIES


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="Verify all stored detector records")
    parser.parse_args()
    for study in (*STUDIES, "electron_inertia.rebooking"):
        module = f"{__package__}.{study}"
        subprocess.run([sys.executable, "-B", "-W", "error", "-m", module, "--check"], check=True)
    antecedents=("row_08.charge_closure", "row_08.modal_attachment", "row_08.particle_hole", "row_08.recipient_chronometry", "row_08.observer_time", "row_08.matched_clock_wire", "row_08.acceptance_controls", "row_09.product_intertwiner",
                 "row_09.native_energy_transfer", "row_09.phase_transport", "row_09.coulomb_source",
                 "row_09.full_sign_shell", "row_09.envelope_echo", "row_09.guide_energy", "row_09.positive_branch", "row_09.current_attachment", "row_09.weak_inertia")
    for study in antecedents:
        module = f"{__package__.rsplit('.', 1)[0]}.{study}"
        subprocess.run([sys.executable, "-B", "-W", "error", "-m", module, "--check"], check=True)
    print(f"All {len(STUDIES)} Mamenas–Visser studies, the electron calibration and {len(antecedents)} particle-source antecedent audits replayed.")


if __name__ == "__main__":
    main()
