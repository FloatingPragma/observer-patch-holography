# Can a station read a clock after a charged return?

**Yes, with a different instrument.** In 32 Spindle settlements with
weaker intermediate measurements, 263 charged journeys returned to
the station where their hand was prepared. Their final signs distinguish
retaining phase from erasing it. Another 32 settlements give the same
distinction on 256 returns. The arrivals also distinguish turning once
per moving write from turning once per crossing. These are detector
readings in a modified Spindle experiment. The final law has not been
found.

[Decisions before measurement](DESIGN.md) · [Instrument](apparatus.py)
· [Routes](routes.py) · [Predictions](predict.py) · [Angle bounds](angles.py)
· [Observers](read.py) · [Numerical audit](audit.py)
· [First sample](signs.json) · [Repeat](repeat_signs.json)
· [Loom control](../../unison_loom/return_clock/README.md)
· [A second reading at the station over the same journey](STATION.md)

## 1 · What changes on a journey?

In [ordinary Spindle](../law.py) any transfer fires a reader at each
end of the write. A fired hand is prepared afresh on either outcome.
Given the contacts and fields, the next station therefore receives the
same hand distribution for any two inputs to the last reset. A
multi-write journey with an intermediate read cannot carry the
earlier preparation through that reset.

Keep the same five levels, turn, pulses, transfers, detectors and sign
alphabet. The ballot already recorded by each home sets a switch.
Even ballots measure sharply and reset. Other ballots use the same
plus projector \(P\) and apply

\[
 K_s=\sqrt{(1+s/3)/2}\,P+\sqrt{(1-s/3)/2}\,(I-P),\qquad s=\pm1.
\]

The chance of sign \(s\) is the squared norm after applying \(K_s\).
Normalize the resulting hand. The two effects sum to identity.
At the final private seal every owner reads sharply. This is a choice
of instrument, including its strength and the positions of stations.

For the arrival forecast hide both signs at each possible intermediate
read. Summing the two branches multiplies the off-diagonal blocks
between \(P\) and \(I-P\) by \(\sqrt{8/9}\) and preserves their
diagonal blocks. Thus a repeated measurement can leave a detectable
phase. The two blocks of the **free turn** are a different split,
the three and the two levels. The erasure control sets their mutual
coherences to zero after each weak read while preserving both within-block
matrices. A second control resets completely. Both use the same triggers.

## 2a · What reaches observers 0 and 319?

They independently reconstruct every active home history. Match both
receipts and all copies. For the 32 paired starts, the Collider and
the ordinary instrument give identical transactions, field readings and
firing masks through all 2,683 active writes summed over the spheres.
Each settlement has its own stop. Seven stop before label 36. Use the
whole available prefix through 36 for transport.

At each contact the two incoming loads and the two outgoing loads are
recorded. Track a unit above or below one along odd exchanges. The
middle load has zero excess. A meeting of opposite units removes both.
A meeting of two equal nonzero units can hide an exchange of identities.
Starting at a charged sharp read, work back to the last sharp reset.
Of 9,386 charged readings, 1,652 start at initialization, 4,095 have
no intermediate read after a station reset and 1,107 more involve
an ambiguous meeting. Those counts are exclusive in that order.
The other 2,532 pass the route test. Their motion establishes continuity
of a reported load difference under the exchange rule. A new unit that
reproduces all the same comparisons would be indistinguishable.

Use opening contrasts, ordered appointments and transfers to reconstruct
the port turns and links. Advance the hand once per write before its
contacts. Sum over intermediate signs and forecast the plus probability
at the end. The terminal answers, digests and seeds never enter that
calculation. The [independent implementation](test_transport.py)
propagates densities for every address in the opposite legal scheduling,
with the native generator and link update. It checks even the arrivals
omitted from the score.

| Spindle arrival test | All 2,532 | 263 returns | 256 repeat returns |
|---|---:|---:|---:|
| Measured plus | 582 | 52 | 57 |
| Expected plus | 545.70 | 55.41 | 56.57 |
| Reset after every weak read | 607.30 | 59.05 | 66.19 |
| Erase phase between the three and two levels | 169.53 | 18.75 | 16.90 |
| Exchange without the link | 525.79 | 33.62 | 32.64 |
| Stop the turn on moving writes | 569.20 | 63.48 | 52.89 |
| Count each crossing on moving writes | 356.04 | 8.27 | 10.14 |
| Substitute the Loom free turn | 322.05 | 34.94 | 15.98 |

The last six rows give lower bounds on the natural log likelihood
advantage over each named alternative. The return column is a subset.
Conditional on the non-hand records, each scored interval starts at
a fixed reset and ends at another. The routes permute hands without
entangling them. No intermediate sign draw is used in two intervals.
With independent detector draws the joint likelihood therefore factors.
This statistical interpretation treats the seeded generator as sampling
the specified probabilities. Each control score uses a normalized
reference forecast and increases each alternative outcome probability
by \(10^{-6}\), capped at one. Under that alternative the expected
likelihood ratio is at most one. A score above \(\log(1000)\)
excludes that control at individual risk 0.001. The comparisons share
outcomes and supply no joint discovery probability.

**An excess that failed to repeat.** Among 1,229 positive units, 306
gave plus against 270.71 expected. The one-sided Poisson-binomial tail
is 0.00445 after rounding up each probability. This subgroup attracted
attention after inspection. The [separate check](DESIGN.md) fixed
one upper-tail test before 32 more settlements. The repeat gives
234 among 1,170 against 247.86 expected, upper tail 0.872. Keep both
results. This comparison gives no reliable sign of a charge asymmetry.

## 2a · What angles can be read independently?

Use only segments of two to four writes with at least one exchange on
**every** write. Vary the two angular increments independently over a
whole turn. In the triplet the axis is fixed and its orthogonal plane
turns by \(x\). The doublet turns by \(y\). With the pulse and link
calibration held fixed, the signs give these outer projections in
radians per moving write. Endpoints here round outwards.

| Sample | Signs | Plane \(x\) | Doublet \(y\) |
|---|---:|---:|---:|
| Spindle | 1,742 | 0–0.761 | 0.957–1.547 |
| Repeat | 1,763 | 0.110–0.995 | 1.043–1.731 |

The repeat excludes both zero turns and equality of the two increments
within this family. The first projection for the plane reaches zero.
The [control](../../unison_loom/return_clock/README.md) retains a
stationary plane. This comparison does not fix a number of full turns.

A second question fixes the Spindle ratio \(y/x=(3+\sqrt5)/2\)
and allows \(0\le x\le2\pi\). Compare motion with an independent
readout from stationary owners. Select sharp homes with at most twelve
active writes since their last reset or preparation. No exchange after
that reset is possible without a fresh trigger. Propagate each owner's
own port pulses and its unbroken free turn during delivery. Verify its
**private** seal sign with the owner's local commitment. That sign
requires a separate disclosure by that owner. It is absent from the
shared delivery to 0 and 319.

| Sample | Moving \(x\) | Local seals | Stationary \(x\) |
|---|---:|---:|---:|
| Spindle | 0.4462–0.5667 | 1,934 | 0.5194–0.5284 |
| Repeat | 0.4624–0.5855 | 1,930 | 0.5181–0.5277 |

The two intervals overlap in each sample. Equality remains possible
alongside a range of differences. Calibration assumes a constant free
turn through the relevant writes and, for the local reading, delivery.

### How the angle bounds work

The numerator is an equal mixture of whole-sample likelihoods on a
64 by 64 grid for the free pair or 4,096 points for a single parameter.
Each point supplies normalized binary probabilities clipped away
from zero and one by \(10^{-6}\). This choice avoids centring both
readers on the programmed turn. A candidate is retained if its
likelihood can reach 0.001 times that mixture. For each true candidate
the same expectation bound applies. Coverage is pointwise under the
specified instrument. There is no adjustment for comparing the
experiments after inspection.

A density on a path of \(k\) writes is a trigonometric polynomial
of degree at most \(k\) in each increment. Each free turn introduces
a phase difference between two of \(0,x,y\). The other operations
are linear and independent of those unknowns. Thus \(2k+1\) equally
spaced samples on each axis suffice for exact interpolation in exact
arithmetic. For seals, propagate the triplet polynomial and the one
doublet phase directly.

Bound all angles between samples. Along a straight segment from the
cell centre the spread of one turn's perturbation generator is at most
\(D=2h\) for cell half-width \(h\), or \(D=\rho h\) for a single
rate with largest multiplier \(\rho\). Subtracting a scalar centres
the generator at norm \(D/2\). Its commutator has trace-norm bound
\(D\). The intervening channels contract trace norm on Hermitian
differences. Two differentiations cost at most \(k^2D^2\) by the
product rule. The derivative of order two has zero trace, so the
probability bound gains a factor of two. Taylor's remainder is at
most \(k^2D^2/4\). For each observed probability add this remainder
and \(10^{-6}\) to its central value. Take the log tangent there,
sum gradients and maximize the resulting linear function over the
cell. Subdivide surviving cells, retaining all components. These
are analytic bounds evaluated numerically. The numerical allowance
is checked by replay, without a formal floating-point certificate.

## 2a · Does a later return take longer?

**A repeated detector sequence can hide a different journey.**
In [L2-151093](revisit.json), home 196 records a departure preparation
at label 27 and receives a positive unit at 30. Its next interval
runs from 30 to 32. Both visits register at 184 and then 196.
The first journey crosses from 196 to 184 and back. The second runs
through 276, 120 and 256 before 184. Three intervening addresses
are invisible in the list of end-of-write readings.

The [retrospective check](revisit.py) compares the first and last
interval with the same preparation, signed unit, origin, destination
and detector addresses, excluding overlapping spans. Here preparation
means the same sphere run and the station's sharp reset. The other
fields can change. Trace each move from the receiving side back
through the local contact slots. Include only groups with the same
ordered crossings for the closest comparison.

| Sample | Same signed endpoints | Same readers too | Same crossings too | Of these, returns to origin |
|---|---:|---:|---:|---:|
| [First](revisit.json) | 60 | 26 | 25 | 4 |
| [Repeat](repeat_revisit.json) | 63 | 32 | 31 | 1 |

On all five matched returns the two spans have equal label counts.
For example, home 53 on L2-139093 sees the route through 55 and
back at labels 8–10 and 10–12. Five repeated groups supply little
power, and a label count alone gives no duration.

Even granting calibrated periods and a two-way light interpretation,
an elapsed interval \(d=2r+w\) determines the light range \(r\)
only with a turnaround \(w\). If its change is bounded above by
\(e\), growth follows from \(d_2-d_1>e\). Two readings of two
periods allow ranges of \(1/4\) and \(3/4\) in either order with
turnarounds \(3/2\) and \(1/2\), or constant range \(1/2\) with
unit turnaround. [Lean checks this conditional implication](Echo.lean).
No light signal or turnaround calibration is supplied by these charges.

## 2b · Physical interpretation

The observations resolve angular advance of an installed instrument
on selected transfer histories. They do not measure a freely moving
particle's proper time. A return to a home has no independently
measured distance or velocity here. The station has a new hand after
an exchange, so it cannot automatically act as an uninterrupted
reference clock for its own round trip. The local comparison uses
other intervals after the last reset. A faster preparation oscillator
and a longer elapsed duration can produce the same sign probabilities.

For an expansion test a late receiver still needs repeated signals
from a matched source, a calibrated turnaround and a stable local
standard. See the [clock and field comparison](../clock_drift/README.md).
The growing set of received origins cannot supply that calibration.
There is no global time, assumed expansion law, independent electron
identification or mass measurement in these results.

## Reproduce

From the repository root install the pinned dependencies and set
`LDC` to a clean [Collider](https://github.com/muellerberndt/large-defect-collider)
checkout at `1510d6f5e11f963990f80451bf813f30eab4ccac`. The Collider
runs the repair kernel and verifies delivery. OPH supplies the Spindle
or Loom detector, independent replay and analysis. Use new output
directories for each run.

~~~sh
p=model.candidate_laws.unison_spindle.return_clock
python -B -m "$p.apparatus" temp/first "$LDC" --fresh
python -B -m "$p.read" temp/first --fresh --verify
python -B -m "$p.apparatus" temp/control "$LDC" --fresh --loom
python -B -m "$p.read" temp/control --fresh --loom --verify
python -B -m "$p.apparatus" temp/repeat "$LDC" --repeat
python -B -m "$p.read" temp/repeat --repeat --verify
python -B -m "$p.revisit" temp/first
python -B -m "$p.revisit" temp/repeat
lean model/candidate_laws/unison_spindle/return_clock/Echo.lean
python -B -m pytest -q -o consider_namespace_packages=true model/candidate_laws/unison_spindle/return_clock
~~~

The [first manifest](manifest.json) and [repeat manifest](repeat_manifest.json)
bind every preparation, write count, file digest and receipt. Each result
gives the SHA-256 of its manifest. The service replays used NumPy 2.3.5
on Windows. Floating arrays and hashes can depend on the platform.
For each local run the verifier requires byte-equivalent decoded arrays
on the same platform. The largest reconstructed operator discrepancy
in Frobenius norm is below \(2.31\,10^{-10}\) across both samples.
The verifier also sums per-write errors with four times the number of
disjoint stages as multiplier, allowing for one pulse and one link per
stage on both sides of the density. It stops above \(5\,10^{-7}\).
Keep the original component files in each replay directory.
