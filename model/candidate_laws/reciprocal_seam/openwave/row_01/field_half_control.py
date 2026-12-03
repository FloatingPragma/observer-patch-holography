"""Compare the whole-charge detector record with a static half-flux control."""

from fractions import Fraction
import json

from ...electric import CHARGE_THIRDS, ElectricField
from .closed_cut import native


def half_field_comparison():
    """Read an exact source-free fixed point on one oriented face."""
    face = (0, 1, 2)
    seams = ((0, 1), (1, 2), (2, 0))
    flux = {(0, 1): 0, (1, 2): Fraction(-3, 2), (2, 0): Fraction(3, 2)}
    field = ElectricField(seams, flux, faces=[face])
    if sum(field.read(*seam) for seam in seams) != 0:
        raise ValueError("The initial field must have zero circulation")

    cuts = [{owner} for owner in face]
    expected = [Fraction(-1, 2), Fraction(-1, 2), Fraction(1)]
    records = []
    for tick in range(5):
        readings = [Fraction(field.enclosed(cut), 3) for cut in cuts]
        if readings != expected or any(field.read(*seam) != value for seam, value in flux.items()):
            raise ValueError(f"The static half-flux control changed at field tick {tick}")
        records.append({"field_tick": tick, "outward_cut_flux_in_e": readings})
        field.step()
    if any(charge == Fraction(-3, 2) for charge in CHARGE_THIRDS):
        raise ValueError("The proposed half-flux control is inside the calibrated matter spectrum")
    return records


def audit():
    source = json.loads(native.OUT.read_text())["archive"]
    readings = native.run(source)
    whole = readings["equal_booked_stop_moments_in_e"]
    halves = readings["half_calibration_moments_in_e"]
    if (whole["cross"], halves["cross"]) != (0, Fraction(1, 4)):
        raise ValueError("The booked stops fail the whole-charge versus half-flux comparison")
    return {"level_202_source": readings["source"],
            "booked_whole_charge_moments_in_e": whole,
            "prepared_half_flux_reference_moments_in_e": halves,
            "source_free_half_flux_field_control": half_field_comparison()}


if __name__ == "__main__":
    print(json.dumps(audit(), indent=2, default=str))
