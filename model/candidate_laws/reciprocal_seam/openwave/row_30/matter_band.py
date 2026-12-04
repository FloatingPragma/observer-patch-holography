"""Neutral single-stock propagation on the periodic two-owner tangent screen."""

import argparse
import json
from math import ceil, cos, pi, sin, tau
from pathlib import Path

import numpy as np
from scipy.sparse import coo_matrix

from model.experiments.joined_seam.replay import KAPPA, LOADS, VACANT, WEAK_UP
from ...electric import CHARGE_THIRDS, repair_terms, swap_term
from ..receipts import matches
from ..row_29.wave_clock import tangent


OUT = Path(__file__).with_name("matter-band.json")
CARRIER = 3 * (KAPPA + 0.5)


def material_generator(size):
    """Assemble the declared sum of seam operators in the one-upper, zero-flux sector."""
    _, _, edges = tangent(size)
    if CHARGE_THIRDS[WEAK_UP] != CHARGE_THIRDS[VACANT]:
        raise ValueError("The tag would write a distinguishable field history")
    for pair in ((WEAK_UP, VACANT), (VACANT, WEAK_UP), (VACANT, VACANT)):
        term = swap_term(*pair)
        if (term.left, term.right, term.flux, term.amplitude, term.collar) != (*reversed(pair), 0, 1, None):
            raise ValueError("The material exchange leaves this joint sector")
        idle, = repair_terms(*pair)
        if (idle.left, idle.right, idle.flux, idle.amplitude, idle.collar) != (*pair, 0, 1, None):
            raise ValueError("The ordinary service is active on this preparation")

    left, right = np.array(edges).T
    degree = np.bincount(np.concatenate((left, right)), minlength=2 * size**2)
    if not np.all(degree == 3):
        raise ValueError("The declared tangent requires three neighbours at every owner")
    # Each incident edge checks the contrast and the odd part of the full swap.
    # An empty-empty edge exchanges identical stocks and reads zero for both terms.
    onsite = KAPPA * (LOADS[WEAK_UP] - LOADS[VACANT])**2 + 0.5
    diagonal = np.arange(len(degree))
    rows = np.concatenate((diagonal, left, right))
    cols = np.concatenate((diagonal, right, left))
    values = np.concatenate((degree * onsite, np.full(2 * len(edges), -0.5)))
    return coo_matrix((values, (rows, cols)), shape=(len(degree), len(degree))).tocsr()


def bloch_columns(size, u_index, v_index):
    """Orthonormal A and B preparations in the tangent's native integer owner order."""
    m, n = np.indices((size, size))
    phase = np.exp(1j * tau * ((u_index * m + v_index * n) % size) / size).ravel() / size
    columns = np.zeros((2 * size**2, 2), dtype=complex)
    columns[::2, 0] = phase
    columns[1::2, 1] = phase
    return columns


def band_frequency(u, v):
    """Angular frequency of either branch relative to the centre of its doublet."""
    return abs(1 + np.exp(-1j * u) + np.exp(-1j * v)) / 2


def sector_parameters(v):
    """Gap and squared longitudinal speed at u=pi+v/2 on the principal transverse zone."""
    if not -pi <= v <= pi:
        raise ValueError("Use transverse phases in the principal zone")
    b = 0.0 if abs(v) == pi else 2 * cos(v / 2)
    return abs(1 - b) / 2, b / 4


def continuum_error(spacing, longitudinal, transverse):
    """Absolute bound on the error in the squared, rescaled frequency at the positive-v cone."""
    if spacing <= 0 or abs(2 * pi / 3 + spacing * transverse) > pi:
        raise ValueError("The scaled transverse mode must lie in the principal sector")
    return (spacing * (abs(transverse)**3 / 8 + abs(transverse) * longitudinal**2 / 4)
            + spacing**2 * longitudinal**4 / 24)


def report():
    # Check every complete Bloch column against the independently assembled seam generator.
    size = 12
    h = material_generator(size)
    for i in range(size):
        for j in range(size):
            u, v = tau * i / size, tau * j / size
            f = 1 + np.exp(-1j * u) + np.exp(-1j * v)
            block = np.array([[CARRIER, -f / 2], [-f.conjugate() / 2, CARRIER]])
            basis = bloch_columns(size, i, j)
            if np.max(abs(h @ basis - basis @ block)) > 2e-13:
                raise ValueError("The free material pulse leaves the predicted two-amplitude column")
            principal = v if j <= size // 2 else v - tau
            gap, speed_squared = sector_parameters(principal)
            p = u - pi - principal / 2
            if abs(abs(f)**2 / 4 - gap**2 - 4 * speed_squared * sin(p / 2)**2) > 2e-14:
                raise ValueError("The discrete longitudinal wave equation fails")

    refinements = []
    for size in (48, 96, 192, 384):
        spacing = tau / size
        for transverse in (-2, 0, 2):
            j = size // 3 + transverse
            for longitudinal in (0, 1, 3):
                i = size // 2 + j // 2 + longitudinal
                frequency = band_frequency(spacing * i, spacing * j) / spacing
                kg_squared = 3 * transverse**2 / 16 + longitudinal**2 / 4
                bound = continuum_error(spacing, longitudinal, transverse)
                if abs(frequency**2 - kg_squared) > bound + 5e-14:
                    raise ValueError("A finite-screen frequency violates the continuum bound")
                refinements.append({
                    "cells_per_axis": size, "longitudinal_mode": longitudinal,
                    "transverse_valley_offset": transverse, "winding_indices": [i, j],
                    "squared_frequency_in_scaled_clock": round(float(frequency**2), 10),
                    "limiting_squared_frequency": kg_squared,
                    "absolute_error_bound": ceil(bound * 10**10) / 10**10,
                })
    return {
        "carrier_energy_in_exchange_units": CARRIER,
        "native_generator_check": {"cells_per_axis": 12, "seam_count": (h.nnz - h.shape[0]) // 2,
                                   "owner_count": h.shape[0], "bloch_columns_checked": h.shape[0]},
        "massless_valleys_in_translation_turns": [["-1/3", "1/3"], ["1/3", "-1/3"]],
        "longitudinal_continuum_speed_in_scaled_translations_per_exposure": "1/2",
        "squared_mass_per_squared_transverse_offset": "3/16",
        "refinements": refinements,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = report()
    if args.verify:
        if not matches(OUT, result):
            raise SystemExit("The periodic neutral material spectrum differs from the deposited results.")
        print("Verified both neutral material bands and the finite-screen continuum bounds.")
    else:
        print(json.dumps(result, indent=2))
