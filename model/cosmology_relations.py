"""Relations that the fixed level-202 census adds to the calibrated cosmology.

The values in :mod:`model.cosmology` follow from the census, the calibrated
pixel and the horizon identification. This module states three further
consequences of a fixed integer census.

* Geometry alone fixes the vacuum curvature in cell-area units,
  ``Lambda * a_cell = 12 pi / C``. In the cell-energy convention of the
  fine-structure chain (one link of length ``sqrt(a_cell)`` per tick of
  ``sqrt(a_cell)/c``) the vacuum rate per tick is ``sqrt(pi/5) 2**-L``. Neither
  depends on the pixel or the Planck length.
* The present-epoch amplitude ``Omega_Lambda h**2 = (H_Lambda / 100)**2`` is
  rigid. Adjacent levels differ by a factor four.
* With the census fixed, ``N = 5 P 4**L`` drifts only through the pixel. If the
  grain relation ``P = phi + sqrt(pi) alpha`` holds at every epoch, the
  continuity law ``w = -1 + (1/3) dlnN/dlna`` turns a measured drift of the
  fine-structure constant into a bound on ``w + 1``.

The clock-rate input is a laboratory measurement supplied as a parameter.
"""

from decimal import Decimal, localcontext

from .cosmology import MPC, PIXEL_AREA, postdictions
from .executable_model.spherical_carrier import COSMOLOGICAL_CARRIER

PI = Decimal("3.14159265358979323846264338327950288419716939937510582097494")
JULIAN_YEAR_SECONDS = Decimal(31557600)

# Optical-clock comparison of Yb+ E3/E2 with Cs: Lange et al.,
# Phys. Rev. Lett. 126, 011102 (2021), alpha_dot/alpha = 1.0(1.1)e-18 per year.
CLOCK_ALPHA_RATE_PER_YEAR = Decimal("1.0e-18")
CLOCK_ALPHA_RATE_SIGMA_PER_YEAR = Decimal("1.1e-18")


def relations(carrier=COSMOLOGICAL_CARRIER, *, pixel=PIXEL_AREA,
              alpha_rate_per_year=CLOCK_ALPHA_RATE_PER_YEAR,
              alpha_rate_sigma_per_year=CLOCK_ALPHA_RATE_SIGMA_PER_YEAR):
    """Return the geometric, rigid-amplitude and capacity-drift relations."""
    with localcontext() as ctx:
        ctx.prec = 60
        base = postdictions(carrier)
        vacuum = base["conditional_vacuum"]
        history = base["conditional_dust_history"]
        cells = Decimal(carrier.cells)
        phi = (1 + Decimal(5).sqrt()) / 2
        tangent = (pixel - phi) / pixel
        hubble_per_year = history["H0_km_s_Mpc"] * 1000 / MPC * JULIAN_YEAR_SECONDS
        per_efold = 1 / hubble_per_year
        return {
            "level": carrier.level,
            "geometry": {
                "Lambda_times_cell_area": 12 * PI / cells,
                "H_Lambda_per_cell_tick": (PI / 5).sqrt() / Decimal(2) ** carrier.level,
                "horizon_radius_in_cell_links": Decimal(2) ** carrier.level * (5 / PI).sqrt(),
            },
            "rigid_amplitude": {
                "Omega_Lambda_h2": (vacuum["H_Lambda_km_s_Mpc"] / 100) ** 2,
                "adjacent_level_factor": Decimal(4),
            },
            "capacity_drift": {
                "assumption": "grain relation P = phi + sqrt(pi) alpha at every epoch",
                "dlnN_dlnalpha": tangent,
                "w_plus_1_per_dlnalpha_dlna": tangent / 3,
                "alpha_rate_per_year": alpha_rate_per_year,
                "w0_plus_1": tangent / 3 * alpha_rate_per_year * per_efold,
                "w0_plus_1_sigma": tangent / 3 * alpha_rate_sigma_per_year * per_efold,
                "alpha_rate_for_w0_plus_1_of_quarter_per_year": Decimal("0.25") * 3 / tangent / per_efold,
            },
        }


if __name__ == "__main__":
    import json

    print(json.dumps(relations(), default=lambda value: f"{value:.10g}", indent=2))
