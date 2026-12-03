"""Infer two rest energies from opposite photon transitions on separately resting tags."""
import argparse
from fractions import Fraction as F
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent


def invert(absorbed, emitted):
    if not absorbed > emitted > 0:
        raise ValueError("A resolved positive recoil split is required")
    lower = 2 * absorbed * emitted**2 / (absorbed**2 - emitted**2)
    upper = lower * absorbed / emitted
    return lower, upper


def run():
    # Arbitrary photon-line readings in a common unit. No rest masses are
    # provided to this calculation. These are ideal instrument controls.
    absorbed, emitted = F(3), F(2)
    lower, upper = invert(absorbed, emitted)
    if not upper**2-lower**2 == 2*absorbed*lower == 2*emitted*upper:
        raise ValueError("Free two-body shell reconstruction failed")
    # Independent recoil kinematics of the upper object after resonant
    # absorption, emitting a photon backward in its instantaneous frame.
    lab_energy = lower + absorbed
    velocity_over_c = absorbed / lab_energy
    gamma = lab_energy / upper
    reserved = emitted*gamma*(1-velocity_over_c)
    predicted = emitted**2/absorbed
    if not reserved == predicted == F(4, 3):
        raise ValueError("Independent backward-return control differs")
    error = F(1, 100)
    # Both inverses are decreasing in A and increasing in D when A>D>0.
    limits = list(zip(invert(absorbed+error, emitted-error),
                      invert(absorbed-error, emitted+error), strict=True))
    for target, (lo, hi) in zip((lower, upper), limits, strict=True):
        if not lo < target < hi:
            raise ValueError("Input error interval lost its central reading")
    return {"domain": "Two single-photon transitions between the same two isolated, stable-enough tagged preparations. Initial lower object at rest for absorption; separately prepared upper object at rest for emission. No other energy carriers, supports or binding changes.",
            "units": "One common, independently calibrated photon-energy unit. No species names or tabulated masses in the inverse.",
            "arbitrary_control_input_absorbed_emitted": [str(absorbed), str(emitted)],
            "lower_upper_inferred_rest_energies": [str(lower), str(upper)],
            "per_line_absolute_error_control": str(error),
            "lower_upper_exact_bounds": [[str(lo), str(hi)] for lo, hi in limits],
            "additional_control": "Absorb A on the resting lower tag, then measure the backward photon on return to lower. Free two-body kinematics gives D^2/A.",
            "backward_photon_energy_from_independent_boost": str(reserved),
            "native_matched_line_pair": None,
            "native_scope": "No reciprocal pair of calibrated free-tag emission and absorption energies was recorded in the published v3 photon and tag assays. A resonance of a bound preparation weighs that preparation. The constituent comparison needs binding and partner energies."}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    result = HERE/"reciprocal-lines.json"
    output = json.dumps(run(), indent=2) + "\n"
    if parser.parse_args().verify:
        if result.read_text() != output:
            raise SystemExit("Reciprocal-line control differs")
        print("Verified two rest energies, recoil error intervals and reverse-line control.")
    else:
        result.write_text(output)
