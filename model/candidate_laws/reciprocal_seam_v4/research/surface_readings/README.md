# What the surface measurements determine

Two planar signals can give the angular correlation of a spherical wave. The
finite tests compare the angular shape, the relative gain needed to translate
a field, and the two thermal peaks of one detector. These are separate
questions. The papers give the derivations and numerical qualifications.

## Preparations and clocks

Use Reciprocal Seam v4 with release `20261203-electric-seams-v1`, sharp shot
zero. The inputs identify the registration and the measured region. Each
launch, repeated trial, intervention and detector calculation here is a
simulated follow-up. The regular triangular calculation uses no finite
chart. The release supplies no origin for a shared clock.

| Registration | Seed | Run manifest SHA-256 |
|---|---:|---|
| Level 202, radius 13,952 | 2026120202 | `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07` |
| Level 8 | 2026120113 | `49f2d2369357562fcd319ada829a6a6359d554bf5776dfe862eb5e21a02c620c` |
| Level 3, inherited booked loop | 2026120113 | `3d219cfc680b34b9ac5a66d3b6e870b5d0a23f1e7370322791dee0dac3801135` |
| Level 2 | 2026120113 | `1224d7926950ec05890252f9d3f1fd155bd05520b7ec89dd8f98c8635c094594` |

**2a · Field readings.** In the field runs the two holders of a seam
correct opposite outward signs and count one free update per matched
continuing local write, including waits. Matter is held during propagation.
[Level 8](level8.json) holds four random sign traces and one electric
release on the complete component of observer 0. On level 202 the
[ten apertures](moments.json) include the three faces at observer 0,
holder 1597151118. Their boundary teams use opposite test circulations.
[The executable observer paper](../../../../../paper/executable_observer_construction.pdf)
also gives a separate level-2 control. Independent switches and a common
switch have the same two-point covariance and different joint [signs](signs.json).
The pulse experiment does not measure the symmetric vacuum fluctuations.

**2a to 2b · Angular comparisons.** [The spacetime paper](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.pdf)
compares the omitted pairs using [distances in travel time units](paths.json).
[The independent pulse file](../carrier_motion/angular_pulses.json) contains
the first ten faces at precision of one part in a billion in absolute units
and the [five additional tests](../carrier_motion/angular_bound.json).
The optional refit masks both directions of each omitted pair. Relative
gains use the same convention for dividing out the area before convolution.
The pulse delay check uses the nine routes to holder 1597177189, slot 1.
A spherical angular shape leaves a normal displacement undetermined.
[Observers Are All You Need](../../../../../paper/observers_are_all_you_need.pdf)
gives the distinction between these comparisons and the translation theorem.

**2a · Two spectra and one clock.** [The transport derivation](../../../../../cosmology/oph_boltzmann_transport_derivation.pdf)
uses the interval clock on the regular primitive sampled every third write,
and a two-width difference detector on the finite charts at every write.
[Level 202](jacobi202.json) and [level 8](jacobi8.json) give the diagonal
and off-diagonal Lanczos coefficients in the cosine coordinate. The replay
constructs Gauss and endpoint Lobatto rules. Both reproduce the 258
rescaled level-202 moments and the 449 recorded level-8 returns per probe
to the stated tolerance. The level-8 coefficients use a separate replay
through order 256. The joint check verifies the [stored linear combinations](multipliers.json)
on each interval of reciprocal thermometer scale. Numerical allowances
cover the finite calculation conditional on the inputs. They do not
cover an uncertain clock, hardware noise or the choice of detector.

**2a · Radiation.** [The sky paper](../../../../../cosmology/oph_cosmology_finite_source_cmb_program.pdf)
distinguishes the assigned post-write pulse from the prepared colour paths.
For the pulse, [rational shifts](pulse_exact.json) on the seam from observer
0 to 1597151119 give the two variances by summing squared shifts and dividing
by four. [Other seams](pulse_results.json) and a [phase control](pulse_contrast.json)
retain the other choices. On separate copies group A compares
[guide signs](../carrier_motion/cut_clock_signs.json) at two local writes
per sweep. The [43 channels](dipole.csv) include measured intensities
and errors from [Fixsen et al., Table 3](https://lambda.gsfc.nasa.gov/data/cobe/firas/doc/FES4_APP_A.pdf#page=21),
the continuum prediction in column `limit` and the interval prediction in
`cell`. [Frequency covariance](firas.json) gives the correlation coefficients
in order of channel separation. The [coincidence test](coincidences.json)
uses a finite matrix clock. It addresses a different measurement.

**2a · Interference and recoil.** [Current trials](current.json) give the
one-charge calibrations and retained count banks on the two four-seat paths.
The wait is measured in local price-only writes. The two-visit
[cycle control](cycle.json) keeps exchange active. The [level-3 loop](loop.json)
advances the field between preparation and measurement and tests holding
versus advancing it during the booked paths. Calibrations reference the
[NIST tables](https://physics.nist.gov/cuu/pdf/JPCRD2022CODATA.pdf#page=45).
[The particle paper](../../../../../paper/deriving_the_particle_zoo_from_observer_consistency.pdf)
tests the [recoil assignment](recoil.json) on separate eight-seat paths,
two local writes per sweep. [Measured transfers](../../openwave/rest_reference/blind_gap.json)
determine the inertia bounds before the [external targets](targets.json)
enter the comparison. The physical mass entries in the
[measurement table](../../openwave/rest_reference/mass_table.csv) stay empty.

## Replay

Use the repository Python environment with NumPy, SciPy and NetworkX. From
the repository root, run the following commands. The scripts read the
deposited measurements, and some regenerate their numerical output next
to the reader. The recoil reader checks the registered paths against the
mounted archive when available. This is a replay of detector calculations.
It does not reconstruct the original settlement.

```sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
pkg=model/candidate_laws/reciprocal_seam_v4/research/surface_readings
for name in modes regular thermal controls current cycle periods dipole coincidences recoil
do
  python -B -Werror "$pkg/$name.py" || exit 1
done
python -B -Werror "$pkg/angular.py" --refit
```
