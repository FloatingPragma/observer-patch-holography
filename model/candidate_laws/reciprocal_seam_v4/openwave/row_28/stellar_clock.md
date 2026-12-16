# Can the oldest clusters fit the Level 202 clock?

**2a → 2b · Conditional comparison.** The corrected local distance network gives
a present expansion rate of 73.264 km/s/Mpc. At that rate the Level 202
vacuum scale permits at most **11.5942 Gyr** on the flat dust clock. The
old component of Galactic globular clusters already reads **13.61 Gyr**.
The incompatibility survives the explicit tolerances below without assigning
a matter fraction, a formation delay or an initial date to the universe.

[Inputs and results](stellar_clock.json) · [Calculation](stellar_clock.py) ·
[Independent integral and rational bounds](test_stellar_clock.py)

## Which clock and horizon?

The [v4 census](census.md) checks observer 0 at offset 1597151118, release
`20261203-electric-seams-v1`, seed 2026120202, manifest SHA-256
`da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`.
Its 13,952 intervals measure neither the age of the clusters nor a horizon.
[Radial acoustic distances and galaxy differential ages](../../../../../paper/tex_fragments/DISCRETE_SPHERICAL_CAPACITY.tex)
selected the integer 202. Keep fixed the calibrated cell area
1.6309682414 ℓP² and identify the **whole** area B = 20 × 4²⁰² times that
cell area with one round four-dimensional de Sitter horizon. The
[horizon implication](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/ObservedSphere.lean)
then gives V = c√(4π/B) = 55.26745 km/s/Mpc. Supply this as the constant
vacuum term in the expansion measured by late comoving observers.

Require their proper clock to span at least the estimated stellar duration A.
This uses the stellar evolution calibration, including the transfer from
Galactic to cosmological clocks. Require the present expansion H₀ on that
clock to lie in the local observers' distance and redshift interval. Neither
transfer follows from the census. The stellar comparison is retrospective,
separate from level selection and from the
[supernova shape test](../../../../../code/cosmology/level202_screen/LEVEL_CHECKS.md).
The distance network overlaps that test.

## A bound using only the lifetime

Use inverse time units throughout. On the interval since stellar formation,
assume a regular history H > V and write

    T(H) = 2 atanh(V/H)/(3V)
    dT/dt = −2 Ḣ/[3(H²−V²)] = I.

Only mean I ≥ 1 over this interval is needed. Flat Friedmann evolution with
constant vacuum and positive residual energy density ρ gives I = 1 + p/ρ
in energy units. Dust saturates the derivative bound and radiation can
only tighten it. Positivity of T at formation gives

    A < T(H₀),     equivalently     H₀ < V coth(3VA/2).

Equality is the limiting infinite initial H. No earlier history enters.
The series T = 2 Σ (V/H)²ⁿ/[3H(2n+1)] decreases with H and increases
with V. Thus the youngest clock, lowest present rate and largest V give
the most permissive test.

## Astronomical inputs and uncertainty

* Valcin et al., [multiple populations, arXiv:2603.04872](https://arxiv.org/pdf/2603.04872#page=15),
  abstract and Eq. (3.3), infer 13.61 ± 0.25 ± 0.23 Gyr from the old
  metal-poor component of their Hubble Space Telescope cluster sample.
  The paper uses 0.25 as the component width. Use the stellar age itself
  and omit their additional 0.2 Gyr. The earlier
  [Gaia analysis](https://doi.org/10.1088/1475-7516/2025/10/030),
  [§5.2](https://arxiv.org/pdf/2503.19481#page=22), gave 13.39 ± 0.10 ± 0.23.
* Casertano et al., [Local Distance Network](https://doi.org/10.1051/0004-6361/202557993),
  [Eq. (1)](https://arxiv.org/pdf/2510.23823#page=13), give 73.50 ± 0.81.
  Use Roy Choudhury's [corrected supernova magnitudes](https://doi.org/10.3847/2041-8213/ae9d80),
  [Eq. (8) and Table 1](https://arxiv.org/pdf/2607.24443v2#page=4),
  73.264 ± 0.806 as primary. Retain the original, complete replacement,
  DES-DOVEKIE propagated-covariance and median-offset variants as checks.
  These share data. The [network cosmography](https://arxiv.org/pdf/2510.23823#page=56)
  and all these updates fix deceleration −0.55 and jerk 1. Treat H₀
  transfer as conditional. For example dust at V and 73.264 gives
  deceleration ½ − 3(V/H₀)²/2 ≈ −0.354. We have no refit of the network.
* Allow twice each quoted width in either direction, adding the two
  stellar widths linearly. Include twice the
  [CODATA Planck-length uncertainty](https://physics.nist.gov/cuu/Constants/Table/allascii.txt)
  of 0.000018 × 10⁻³⁵ m around 1.616255 × 10⁻³⁵ m. These are tolerance
  boxes. No joint coverage, Gaussian significance or independence is assumed.

Across these boxes H₀ ≥ 71.341, A ≥ 12.65 and V < 55.27. The exact
series bound gives T < 12.173 Gyr. Finer integer levels only reduce T.
At level 201 or coarser, V > 110 exceeds every tested H₀ ≤ 75.12.
Thus **no integer works under the joint assumptions**. At 202 the rate
would have to fall below 69.924, over 1.41 below even the lowest allowed
local rate, or the horizon area fall below 92.4% of its calibrated value
if changing only that identification.

**Controls.** Replacing the local rate by the [Planck base-ΛCDM inference](https://arxiv.org/abs/1807.06209)
of 67.4 gives 13.644 Gyr and permits the central stellar age with no
formation delay imposed. Alternatively, retaining the local measurements
requires mean I below 0.963 even at the most permissive corner. A residual
fluid with constant p/ρ = −0.2 permits the central duration. This last
case tests the derivative hypothesis. Neither alternative is inferred by
the registered pulse records. The discrepancy tests the joint horizon,
history and clock assignments and leaves the underlying v4 law open.

From the repository root, run `python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_28.stellar_clock`.
