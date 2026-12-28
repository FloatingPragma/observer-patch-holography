"""Numerical resolutions and exact competing ledgers for the OW-24 test."""

from fractions import Fraction
from math import hypot, isclose, sqrt

MASS_MU = 105.6583755  # MeV, rounded standards used for the apparatus examples
MASS_E = 0.51099895


def at_rest_energy(missing_mass):
    return (MASS_MU**2 + MASS_E**2 - missing_mass**2) / (2 * MASS_MU)


def mass_squared(vector):
    energy, *momentum = vector
    return energy**2 - sum(component**2 for component in momentum)


def check():
    endpoint = at_rest_energy(0)
    window_kev = 1000 * (endpoint - at_rest_energy(2 * MASS_E))
    print(f"Free-parent endpoint {endpoint:.5f} MeV, neutral-only strip {window_kev:.3f} keV")
    assert isclose(window_kev, 4.9426, abs_tol=0.001)
    beta = 5e-5
    momentum = sqrt(endpoint**2 - MASS_E**2)
    lab_energy = (endpoint - beta * momentum) / sqrt(1 - beta**2)
    fake_mass = sqrt(MASS_MU**2 + MASS_E**2 - 2 * MASS_MU * lab_energy)
    assert 0.746 < fake_mass < 0.748
    print(f"Unaccounted boost mimics {fake_mass:.3f} MeV of invariant mass")

    # A separately tagged photon can make the total residual nearly at rest.
    p = 52.50
    missing = MASS_MU - p - hypot(MASS_E, p)
    lo = sqrt((missing - 0.20)**2 - 0.25**2)
    hi = missing + 0.20
    assert 0 < lo < hi < 2 * MASS_E
    photon_budget = 0.10  # total stray photon energy in the residual rest frame
    remainder_lo = sqrt(lo**2 - 2 * lo * photon_budget)
    print(f"Radiative example: missing mass [{lo:.3f}, {hi:.3f}] MeV, "
          f"nonphotonic mass at least {remainder_lo:.3f} MeV")
    assert 0.262 < remainder_lo < 0.264

    # Exact positive and negative controls, in units of total missing energy.
    # Two counterpropagating photons look identical to one massive neutral.
    half = Fraction(1, 2)
    photons = [(half, half), (half, -half)]
    assert all(mass_squared(p) == 0 for p in photons)
    assert tuple(map(sum, zip(*photons))) == (1, 0)
    # At the charged threshold itself two opposite massive charges fit.
    charged_pair = [(half, 0), (half, 0)]
    assert all(mass_squared(p) == half**2 for p in charged_pair)
    assert tuple(map(sum, zip(*charged_pair))) == (1, 0)
    # Parallel and opposite unresolved photon pairs certify the lower
    # and upper photon invariant at fixed nonzero h.
    h = Fraction(1, 10)
    for k, expected in [(h, 1 - 2 * h), (0, (1 - h)**2)]:
        remainder = (1 - h, -k)
        assert mass_squared(remainder) == expected


if __name__ == "__main__":
    check()
