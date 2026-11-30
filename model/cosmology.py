"""Level-202 cosmological postdictions on the declared horizon and FLRW branch."""

from decimal import Decimal, localcontext

from .executable_model.spherical_carrier import COSMOLOGICAL_CARRIER


PI = Decimal("3.14159265358979323846264338327950288419716939937510582097494")
PIXEL_AREA = Decimal("1.6309682414")  # Displayed gauge-width root, in Planck areas.
PLANCK_LENGTH = Decimal("1.616255e-35")  # CODATA 2022 central value in meters.
C = Decimal(299792458)
PLANCK_CONSTANT = Decimal("6.62607015e-34")
BOLTZMANN = Decimal("1.380649e-23")
G = Decimal("6.67430e-11")
MPC = Decimal("3.0856775814913673e22")
GYR = Decimal(31557600) * 10**9
PLANCK_MATTER_FRACTION = Decimal("0.3153")  # Planck 2018 base flat LCDM benchmark.


def postdictions(carrier=COSMOLOGICAL_CARRIER, *, matter_fraction=PLANCK_MATTER_FRACTION):
    """Report a fixed-area horizon and an optional calibrated flat dust history.

    The observer age is elapsed proper time from the dust solution's a=0 limit
    to a=1 on a comoving clock. The de Sitter horizon time is a separate scale.
    The matter fraction sets the epoch of the dust history. It is supplied by
    astronomical calibration.
    """
    with localcontext() as ctx:
        ctx.prec = 60
        capacity = Decimal(carrier.cells) * PIXEL_AREA / 4
        radius = PLANCK_LENGTH * (capacity / PI).sqrt()
        frequency = C / radius
        curvature = 3 / radius**2
        vacuum = {
            "area_m2": 4 * PI * radius**2,
            "entropy_nats": capacity,
            "entropy_bits": capacity / Decimal(2).ln(),
            "Lambda_lP2": 3 * PI / capacity,
            "Lambda_m_minus_2": curvature,
            "H_Lambda_per_second": frequency,
            "H_Lambda_km_s_Mpc": frequency * MPC / 1000,
            "horizon_radius_m": radius,
            "horizon_time_Gyr": 1 / (frequency * GYR),
            "vacuum_doubling_time_Gyr": Decimal(2).ln() / (frequency * GYR),
            "vacuum_acceleration_per_second2": frequency**2,
            "vacuum_energy_density_J_m3": curvature * C**4 / (8 * PI * G),
            "de_Sitter_temperature_K": PLANCK_CONSTANT * frequency / (4 * PI**2 * BOLTZMANN),
        }
        result = {
            "level": carrier.level,
            "carrier": carrier.census(),
            "calibration": {
                "selection": "observation-selected uniform fourfold sphere",
                "area_per_cell_lP2": PIXEL_AREA,
                "Planck_length_m": PLANCK_LENGTH,
                "horizon": "whole-screen area entropy is the correctable capacity of one de Sitter horizon",
                "arithmetic_digits_are_measurement_precision": False,
            },
            "conditional_vacuum": vacuum,
        }
        if matter_fraction is not None:
            matter_fraction = Decimal(matter_fraction)
            if not matter_fraction.is_finite() or not 0 < matter_fraction < 1:
                raise ValueError("the flat dust-plus-vacuum history needs 0 < matter fraction < 1")
            ratio = matter_fraction / (1 - matter_fraction)
            x = 1 / ratio.sqrt()
            result["conditional_dust_history"] = {
                "matter_fraction_at_a1": matter_fraction,
                "matter_to_vacuum_ratio_at_a1": ratio,
                "H0_km_s_Mpc": (1 + ratio).sqrt() * vacuum["H_Lambda_km_s_Mpc"],
                "comoving_age_at_a1_Gyr": 2 * (x + (1 + x*x).sqrt()).ln() / (3 * frequency * GYR),
                "acceleration_transition_redshift": ((2 / ratio).ln() / 3).exp() - 1,
            }
        return result
