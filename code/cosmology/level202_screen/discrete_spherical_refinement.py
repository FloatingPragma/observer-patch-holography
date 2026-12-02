"""Area, horizon radius, cosmological constant and vacuum rate of the level-202 screen.

Run from the repository root:
    python3 code/cosmology/level202_screen/discrete_spherical_refinement.py

Level L of the fourfold icosahedral refinement has 20*4**L cells. Premise A1
fixes our Universe on level 202. Each cell carries the calibrated area
P*l_P**2, so the screen has the area A = 20*4**202*P*l_P**2. Identifying that
area with one round de Sitter horizon gives R = sqrt(A/(4*pi)),
Lambda = 3/R**2 = 12*pi/A and the vacuum rate H = c/R. The cell-area
calibration and the horizon identification are premises of these values.
Decimal precision controls arithmetic only.
"""

from decimal import Decimal, localcontext
import json


def report() -> dict:
    with localcontext() as ctx:
        ctx.prec = 60
        pi = Decimal("3.14159265358979323846264338327950288419716939937510582097494")
        pixel = Decimal("1.6309682414")
        lp = Decimal("1.616255e-35")
        c = Decimal(299792458)
        mpc = Decimal("3.0856775814913673e22")

        def fmt(x: Decimal) -> str:
            return format(x, ".17E")

        def screen(level: int) -> dict:
            cells = 20 * 4**level
            area = cells * pixel
            radius = (area / (4 * pi)).sqrt()
            rate = c / (lp * radius)
            return {
                "cells_exact": str(cells),
                "area_lP2": fmt(area),
                "area_m2": fmt(area * lp**2),
                "R_dS_m": fmt(lp * radius),
                "Lambda_lP2": fmt(12 * pi / area),
                "Lambda_m_minus_2": fmt(12 * pi / (area * lp**2)),
                "H_dS_s_minus_1": fmt(rate),
                "H_dS_km_s_Mpc": fmt(rate * mpc / 1000),
            }

        return {
            "inputs": {
                "level": 202,
                "level_source": "premise A1, claims/axiom_registry.yaml",
                "pixel": str(pixel),
                "pixel_source": "paper/tex_fragments/DISCRETE_SPHERICAL_CAPACITY.tex",
                "cell_area": "P*l_P**2 per carrier cell",
                "hierarchy": "20*4**L cells; uniform fourfold icosahedral refinement",
                "horizon_identification": "screen area equals the area of one round de Sitter horizon",
                "planck_length_m": str(lp),
                "planck_length_source": "https://physics.nist.gov/cuu/pdf/all.pdf",
                "arithmetic_precision_digits": ctx.prec,
                "printed_precision_is_physical_uncertainty": False,
            },
            "levels": [{"level": level, **screen(level)} for level in (201, 202, 203)],
            "level202": screen(202),
        }


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
