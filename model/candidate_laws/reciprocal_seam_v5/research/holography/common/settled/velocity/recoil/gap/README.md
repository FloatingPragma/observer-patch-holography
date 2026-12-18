# A frequency gap timed by a charge clock

**A moving negative in a neutral line gives a measurable band
splitting.** On the 80-home Level 4 line the half splitting is
1.14324 ± 0.00038 radians per radian of an adjacent charge clock.
Changing only the prepared electric profile brings it to 3.42418.
The signal depends on the field and the timing of the contacts.
It gives no intrinsic rest energy for the negative.

[Release plan and pins](PLAN.md) · [Preparation, clocks and proof](BAND.md) ·
[Park plan](FRINGE_PLAN.md) · [Frequency and spatial measurements](SPECTRUM.md)

**[Two instruments date the same releases](CLOCKS.md).**
An electric clock and a three-home colour clock recover every
one of 98 hidden date pairs. Their readings suffice to predict
392 return and arrival probabilities without fitting any motion
data. The ratio of their ticks ranges from three to seven.

**[Can the charge carry its own clock?](MOVING.md)** The negative
and a vacancy deliver a coherent orientation to seven selected
receivers. A single ticking frequency cannot explain the arrival
patterns even with unknown and random times of flight. The test
uses the measured probabilities before conditioning on arrival.

## Which records are new?

Use a fresh replica at the registered Level 202 World opening
and another on a complete Level 4 sphere. The former inherits
the selected line and priorities from the seven journals. All
launches, clock readings and later detections here are new
simulation experiments. The receivers prepare a negative of
charge −3 in thirds among neutral singles. They start with zero
fields and measure transfers which leave the successive outward
links at −1 and −2 alternately. The probability of reaching
the first launch is 0.49612 on World and 0.49052 on Level 4.
For a launch three homes farther along it is 0.49566 and
0.49006. The [release record](counts.json) retains the weights of
each selection. The later readings concern accepted launches.

A contact counts its own services. The homes H and Y beside the
line compare a charge before and after the window. Their phase
advance per service is Θ. Each home records b comparisons,
including waits, during one full list. Return counts at the
first two services fix the band parameters. The neutral first
return calibrates the exchange. A one-pulse reading, the opening
and the Y marginal at 16 services from launch zero calibrate the
clock. Predict later returns, arrivals in the far half, Y and
the two joint hits on both launches through 128 services.
The [reader](reader.py) finds no missed intervals on the seven
alternating releases and two stronger controls. The joint questions
at the calibration stop share its copies.

| Line and number of homes | b | Half gap per service | Half gap per charge radian |
|---|---:|---:|---:|
| World 8 | 3 | 0.034829 ± 0.000006 | 1.25384 ± 0.00024 |
| World 12, Level 4 at 12 and 40 | 4 | 0.044648 ± 0.000005 | 1.20550 ± 0.00015 |
| Level 4 at 48 and 72 | 5 | 0.054466 ± 0.000004 | 1.17647 ± 0.00010 |
| Level 4 at 80 | 7 | 0.074099 ± 0.000003 | 1.14324 ± 0.00006 |

The change of interior phase h per additional charge radian is
1.500 ± 0.002 on each of three extensions of the route. This is
the half difference of the two electric prices in clock units.
With the supplied stronger profile 0, −3 the 80-home result becomes
3.42418 ± 0.00006 at the same charge and b. With zero fields at
release the alternating formula would require a cosine above one.
For a neutral mark in vacancies the early readings admit zero
splitting. An intervening position copy changes the second
return in every case. The [checks](test_gap.py) also compare
all 120 orders on six homes.

## Can a receiver see the splitting without the early fit?

Split the negative between the line and a spare beside its
first home. Recombine after a chosen delay. The spare's four
binary [fringes](fringes.json) resolve all 12 and 80 frequencies
against each of two references. Each line shows one frequency
inside the periodic gap. On Level 4 a separate [spatial survey](spatial.json)
places that response near the far end. Five other frequencies
form standing waves. A fit to the outer two predicts the three
in between under the discrete dispersion. The exact continuum
formula misses all three on the measured branch.

| Estimate on the 80-home release | Interior half gap in radians per service |
|---|---:|
| Early returns | 0.0740986 ± 0.0000027 |
| Five standing waves | 0.0740986 ± 0.000024 |
| Decay near the boundary and fitted slope | 0.0740986 ± 0.000015 |
| Isolated electric contacts | 0.0740986 ± 0.0000065 |

The standing waves give inverse dispersion curvature
0.00239931 ± 0.00000113 charge radians per home squared for
the envelope at the band edge. That is a kinetic coefficient
relative to the journal ruler. The [electric work check](work.json)
also separates a phase conversion from the accumulated generator
expectation in the periodic continuation. The two give 0.063513
and 0.025815 per comparison respectively in the same units,
with radii below 0.000015. Equating them fails.

These measurements establish a clock comparison on controlled
one-dimensional releases. The periodic continuation supplies
the meaning of the gap. A universal clock, proper distances,
the energy of preparing and maintaining the medium and the
absolute energy origin remain undetermined here. The data do
not identify an electron. Spatial spin, exchange statistics and
persistence on independent three-dimensional paths would have
to be measured for the same excitation.

## Precision and replay

The grouped samples simulate binary or multinomial reports on
identically prepared copies. They use the actual gate probabilities
with fixed seeds. Their large counts are computational precision,
not a count of preparations in the archive. Every terminal bank
uses 2^52 copies and the park, spatial and electric banks use
2^60. For N trials use the Hoeffding radius √(20/N) for each
proportion. Even summing twice exp(−40) over 20,000 such questions
gives less than 1.7 × 10⁻¹³ under independent sampling within
each bank. The bound concerns sampling at the stated settings.
It does not cover selecting the line, choosing a branch or
changing the instrument.

Allow another 2.6 × 10⁻⁹ for rounded cumulative probabilities in
the terminal instrument, 7 × 10⁻¹¹ for the park and electric
instruments and 7 × 10⁻¹⁰ for the spatial instrument. The
[park replay](fringes.py) checks each stored probability centre
against the gates and verifies the SHA-256 of the regenerated
little-endian signed 64-bit counts. Only counts enter the fringe
reader. Scalar calculations use interval arithmetic. Matrix
calculations include numerical allowances and independent replay
checks. The bounds assume those allowances cover floating-point
error.

Follow the [parent setup](../README.md#replay) including the
pinned Collider checkout. The five generators compare records
by default. Use `--write` on a generator to regenerate its
record. Regenerate the park record before the spatial one.

```sh
p=model.candidate_laws.reciprocal_seam_v5.research.holography.common.settled.velocity.recoil.gap
python -m "$p.experiment" --ldc "$OPH_LDC_ROOT"
python -m "$p.fringes" --ldc "$OPH_LDC_ROOT"
python -m "$p.spatial" --ldc "$OPH_LDC_ROOT"
python -m "$p.work" --ldc "$OPH_LDC_ROOT"
python -m "$p.two_clocks" --ldc "$OPH_LDC_ROOT"
python -m "$p.date"
python -m "$p.reader"
python -m "$p.inference"
python -m pytest -q -o consider_namespace_packages=true model/candidate_laws/reciprocal_seam_v5/research/holography/common/settled/velocity/recoil/gap
```
