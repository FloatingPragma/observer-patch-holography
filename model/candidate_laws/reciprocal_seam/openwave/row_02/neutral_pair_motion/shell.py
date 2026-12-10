"""Test relativistic dispersion with momentum proportional to a ring translation phase."""
import json
from math import cos, pi, sqrt
from pathlib import Path

HERE = Path(__file__).parent
energy = json.loads((HERE / "readings.json").read_text())["band_diagnostic"]["energies_at_nonnegative_phases"]
gaps = [item - energy[0] for item in energy]

# Relativistic K(j) obeys K(j) * (2R + K(j)) = j**2 * (c p1)**2.
first, second = gaps[1:3]
rest_energy = (second**2 - 4 * first**2) / (2 * (4 * first - second))
energy_at_first_momentum_squared = first * (2 * rest_energy + first)
assert rest_energy > 0 and energy_at_first_momentum_squared > 0
for j in (3, 4):
    prediction = sqrt(rest_energy**2 + j**2 * energy_at_first_momentum_squared) - rest_energy
    assert prediction > gaps[j]
    print(f"Phase {j}: shell predicts {prediction:.8f}; finite generator gives {gaps[j]:.8f}.")

# Use the independent trial energies and their Rayleigh–Temple bound from README.md.
# Their finite difference is unaffected by an arbitrary common energy zero.
approximate = [17 - cos(pi * j / 9)**2 / 17 for j in (2, 3, 4)]
residual_bound = 18 / 17**4
per_energy_error = residual_bound / 17**3 + residual_bound**2 / 14
discrete_curvature = approximate[2] - 2 * approximate[1] + approximate[0]
upper = discrete_curvature + 4 * per_energy_error
assert upper < -0.00688
observed = energy[4] - 2 * energy[3] + energy[2]
assert abs(observed - discrete_curvature) <= 4 * per_energy_error
print(f"Second difference {observed:.8f}; certified upper bound {upper:.8f}.")
