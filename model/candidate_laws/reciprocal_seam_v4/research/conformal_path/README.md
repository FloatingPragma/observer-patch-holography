# Conformal fields from prepared observer comparisons

**[A holographic test with two receiver centres](../carrier_motion/SURFACE_KERNEL.md)** compares the angular integral of the limiting current with sighting probabilities of two independently released marks. Single-mark angular profiles predict 153 distinct pair probabilities in each frame. The current windows and the conversion to a physical clock have different evidence.

The [construction paper](../../../../../paper/executable_observer_construction.pdf#page=59)
gives the derivation in sections 19 and 20. Use the [v4 release](../../SPEC.md)
for the path and the [parent face step](../../../reciprocal_seam/SPEC.md)
for the surface. The two experiments share a limiting current comparison.
They use different preparations. No single simulation of concurrent moving
matter and radiation enters this calculation.

**[A third translation from the surface field](#a-third-translation-from-the-surface-field).** Two measurements of the 2+1 dimensional scalar give the correlations of a 3+1 dimensional free scalar. A triple comparison distinguishes the unfiltered result on a single patch from the Gaussian limit. [One increasing history](../carrier_motion/RECONSTRUCTION.md#one-surface-history-and-the-growing-ball) gives that limit on the regular patch.

## What the observers read

| Comparison | Records and control | Scope |
| --- | --- | --- |
| [Two packets](collision.json) | Holders compare the phase and arrival of both outgoing colours. Changing only the double contact leaves the arrival nearly unchanged and shifts the phase. | A direct evolution of up to 512 holders. Each sweep counts two matched writes per participant. |
| [Endpoint fields](four.json) | Two interference settings read the visibility. Divide the four-cut result by the product for pairs 13 and 24. Leaving the negative modes empty gives one. | A finite mode detector after the fixed-packet limit. The negative-mode preparation, coherent analyser and charge lattice are choices. |
| [Surface](surface.json) | Holder 1 reads a direct difference. Holders 0 and 2 add their two differences. Flipping one sign breaks agreement. | Fully enrolled charts at levels 1 to 3 in action units. The separate planar calculation compares two smooth apertures and two angular filters. |
| [Common sky](sky.json) | Two observers compare the same six field components after a boost. Omitting the solid-angle change breaks agreement. Losing a polar cap loses part of the signal. | Spectral quadrature of the resulting free field. The participants need bearing and delay calibration and access to the same current reports. |
| [Transport](comparisons.json) | Holders compare the last colour under two priorities, then send one colour through vacancies. | The first experiment resolves the order. The second leaves the colour map scalar. Neither supplies a non-Abelian gauge field. |

The modular calibrations refer to the shared pair algebra and to complete
oscillator modes respectively. A tick is a written record. The observers
match the release and visits. A tracial single-colour marginal alone
cannot calibrate a tick. The horizon, available algebras and matched
writes are assumptions of these experiments.

## Comparing the colour vacuum with the history of one seam

[Theorem 16.1](../../../../../extra/yang_mills_gap_clay_problem.pdf#page=38)
derives the short-distance joint probabilities of the interacting SU(3)
lattice vacuum on a specified range of scales. [Corollary 16.4](../../../../../extra/yang_mills_gap_clay_problem.pdf#page=45)
identifies the same invariant comparisons on a single regular seam.
The histories and the lattice are separate preparations with a common
set of tests. The field theory on that domain is conformal and gapless.

The [calculation](colour_sky.py) keeps every cross covariance among
1,152 temporal windows. For eight independent families the centered
normalized magnetic square has pair comparison 1/256 and triple
comparison 1/20,736 in the limit. Reusing one family eight times
keeps the pair and multiplies the triple by √8. The [finite quadratures](colour_sky.json)
compare the temporal construction with the quadratic spatial curl.
Neither is a simulation of the full growing interacting torus.

[Scaling.lean](Scaling.lean) checks the trial oscillator bound, energy
subtraction, two-sided commutator identity, one-lag inequalities and
third-comparison arithmetic, the clock cross ratio and the cancellation
between two modular motions. [Section 16](../../../../../extra/tex_fragments/COLOUR_SCALING.tex)
gives the operator estimates and the limiting argument.

[RepairComparison.lean](RepairComparison.lean) checks the finite
weighted path inequality, the combination of mixing and energy
bounds and the optimum in the heat-kernel estimate.
[Section 18](../../../../../extra/yang_mills_gap_clay_problem.pdf#page=58)
derives the analytic comparisons for two specified repairs of
the gauge vacuum. Neither has been identified with spontaneous
seam repair.

[Section 19](../../../../../extra/yang_mills_gap_clay_problem.pdf#page=61)
recovers delayed gauge comparisons from the equal-time distribution
under a specified kinetic term and clock calibration. [RecordHeat.lean](RecordHeat.lean)
checks the scalar variance, gap, resolvent and frequency inequalities.
The [finite calculations](../../../../../code/yang_mills/README.md#a-delayed-reading-from-equal-time-records)
use two different preparations on a square. The SU(2) calculation
bounds the full gap. The SU(3) calculation predicts a delayed reading
using finitely many character moments. Neither supplies a continuum
mass gap.

[Section 20](../../../../../extra/yang_mills_gap_clay_problem.pdf#page=71)
recovers a detector’s spectral threshold from ordered comparisons.
[Two clocks](../../../../../code/yang_mills/README.md#what-two-clocks-can-decide-together)
give an example in which the receivers can distinguish a gapless model
from a gapped one by a joint reading even though their individual
sequences agree in both models. The detector and clock conversion are
specified for this comparison. [Section 21](../../../../../extra/yang_mills_gap_clay_problem.pdf#page=75)
bounds the effects of limiting a gauge measurement to a patch.
The [adjacent squares](../../../../../code/yang_mills/README.md#what-a-neighbouring-square-changes)
are a separate synthetic gauge preparation. Its realization on v4 is open.
[LocalGap.lean](LocalGap.lean) checks the scalar filter bounds, the
two clock factors and sign margin, the coupling identities, the electric
tail and the quadratic form estimate.

The [local clock calculation](../../../../../code/yang_mills/README.md#each-receivers-clock-on-the-conformal-domain)
uses the ordered comparisons of the limiting vacuum. It distinguishes
matching two written events from identifying their modular separation.
The Gibbs calibration in the finite colour program and the limiting
vacuum clock have separate hypotheses.

[SeparatedRepair.lean](SeparatedRepair.lean) checks the finite operator
identity in [section 22](../../../../../extra/yang_mills_gap_clay_problem.pdf#page=82).
It excludes a commuting repair transfer on the calibrated colour
comparison if no repair changes both separated probes. The
[control](../../../../../code/yang_mills/separated_repair.py) tests
the scope of this exclusion by changing the support.

[ConditionalRepair.lean](ConditionalRepair.lean) checks the scalar
inequalities in [section 23](../../../../../extra/yang_mills_gap_clay_problem.pdf#page=85).
The analytic proof uses conditional replacement on the specified
compact link law. Its [fixed-spacing predictions](../../../../../code/yang_mills/README.md#what-one-conditional-repair-predicts)
include an order effect on two squares and a limit of local
comparisons as the boxes grow. Identifying those conditional
operations with a native v4 process remains open.

## A comparison from derivatives at one receiver

[Sections 24 and 25](../../../../../extra/yang_mills_gap_clay_problem.pdf#page=94)
show how an observer with access to local spatial derivatives and
ordered readings on an open time interval can test a proposed joint
energy and momentum bound. [ObserverDerivatives.lean](ObserverDerivatives.lean)
checks the algebra of the energy cuts and the signed combinations.
On the conformal domain, local invariant products and derivatives
on one history determine their spacetime comparisons.

The [calculation](curvature_history.py) reads derivatives of a centred
magnetic square on one prepared seam and predicts a comparison between
two shifted settings. The [three grids](curvature_history.json)
retain every cross term between the windows. Their Taylor error bounds
apply within each grid. The [test](test_curvature_history.py) builds
the individual frequency vectors on a smaller grid to check both the
derivatives and the withheld comparison. The
[continuum calculation](../../../../../code/yang_mills/README.md#what-a-single-square-can-predict)
varies the spatial calibration with the clock fixed.

## A signed comparison between observers 1 and 10

The [three-reading test](../../../../../extra/yang_mills_gap_clay_problem.pdf#page=116)
uses the same magnetic component three times. Observer 1 supplies
the first reading and observer 10 the other two at a matched
distance of 3/2 along axis 3. Each Euclidean delay is one in the
calibrated chart. Obtain the ordered entries from the observers'
own clock windows. Withhold the centred third moment and divide
it by the square root of the product of the three centred pairs
when testing the prediction.

For eight independent components the prediction is −1 transverse
and +1 axial. [The calculation](square_triangle.py) retains all
complex cross-window terms on a prepared regular seam. The
[three grids](square_triangle.json) include a control reusing one
channel, which gives magnitudes √8. The
[direct check](test_square_triangle.py) uses every frequency
vector on a smaller grid. This is a test of the prepared free
field and its calibration. It does not identify the gauge group
or establish an interaction. [TransportedAperture.lean](TransportedAperture.lean)
checks the triangle constants and finite steps in the
[fixed-distance and repair arguments](../../../../../code/yang_mills/README.md#fixed-separation-for-each-group).

## Infer which colour routes meet

With coherent control of the held pair, observers 1 and 10 can run
[finite colour comparisons](../../../../../code/yang_mills/README.md#which-colour-routes-meet).
The two receivers recover the same twelve shared links from different
readings and predict a sixth face probability. This uses a supplied
relative-frame experiment. It does not identify colour curvature in
the single-vacancy transport test above. [Returns.lean](Returns.lean)
checks the odd part of the complete probe response, the electric phase
sum, two delay identities, the pair probability and the cube arithmetic.
It also checks the finite mismatch update and rational inequalities in
the [fixed-spacing gap estimate](../../../../../extra/yang_mills_gap_clay_problem.pdf#page=33).
The passage to the physical transfer and the spectral bound are
mathematical arguments in the paper.

## Compare individual records

[One simulated record](record.json) lists two compatible quadratures at
each of 18 bearings, in units of 1/256. Each is a derivative current
with Fourier aperture exp(−|k|/2) and variance six. The list samples
the Gaussian sky limit. It is separate from the chart calculations.

Observer A predicts the boosted electric reading from the 03 and 13
components. Observer B uses a different polarization basis, aberrated
directions and the transformed delay widths to read the same list.
Both give −0.253445, with a worst-case input rounding error of 0.001539.
Shifting every bearing label by one gives −0.204221, outside this
uncertainty. The test also compares all coefficients, so agreement
holds for every common list. This requires that each participant
receive the same signed pointer records with the same origins.
The sealed home journal of the base law does not perform this extra
delivery for later measurements.

## What every owner can reconstruct

[Theorem 20.11](../../../../../paper/executable_observer_construction.pdf#page=78)
uses one selected seam per owner on fully enrolled spheres. At each
resolution the same list of frequency bands works at every owner,
including owners next to pentagons. Each owner can find the bands
from phase readings and translate the filters on its own calibrated
record clock. The ordered comparisons converge to the free Maxwell
field. The choice of angular channels, faithful clock reference,
repeatable vacuum preparation and increasing record horizon are inputs.
The [exact frequency counts](sphere_history.json) from
[sphere_history.py](sphere_history.py) cover every seam through Level 3.
At Level 3 there are 151 frequencies visible at all 1,920 seams.
The counts are properties of the full enrollment geometry. The
registered irregular charts have a separate analysis below.

[Theorem 20.12](../../../../../paper/executable_observer_construction.pdf#page=81)
limits what those local records can share. For any one unit-variance
linear field reading, some central owner misses at least one third
of its variance even with all three individual histories. Two owners
can test a proposed common reading using their mixed phase response.
Identical one-address probabilities leave the relative sign undecided.

### A shared field from boundary comparisons

[Theorem 20.13](../../../../../paper/executable_observer_construction.pdf#page=81)
reconstructs the field on the full sphere from signed histories on
the original triangle sides plus one interior row per base triangle.
[Boundary calculations](boundary_records.py) check the linear identities
modulo 65537. At Level 5, [1,560 histories of length 60](boundary_records.json)
recover both central counts at all 30,720 seams. A disturbance alternating
under reflection vanishes on the original sides forever. The added
rows detect it. [The wiring check](check_full.py) compares the incidence
and face areas with the independently exported Collider meshes at
levels 1 through 5.

[Proposition 20.14](../../../../../paper/executable_observer_construction.pdf#page=82)
derives the required ordered covariances from sign probabilities.
On Level 2, receivers A and B combine different
[boundary sign means](boundary_signs.json). Each uses 15 single
addresses and 30 disjoint pairs through stop four. The
[prediction](boundary_prediction.json) for a seam absent from both
inputs gives phase and quadrature hits **0.975292 and 0.570933**.
Erasing the mixed readings gives 0.583541 and 0.438661. The
[calculation](boundary_pointers.py) assumes complex log errors at
most 10⁻¹⁰ for its propagated bound of 3.22 × 10⁻⁶ per hit.
The [tests](test_sphere_history.py) recompute every input and prohibit
the inference from calling the mode solver or direct target calculation.
These are synthetic predictions with repeated settings. Access to all
the signed comparisons and their delivery to participating receivers
are assumptions.

### A registered calibration without the wiring in the predictor

[Theorem 20.9](../../../../../paper/executable_observer_construction.pdf#page=75)
uses two phase readers to test a linear transfer and bound its error.
The [preparation](phase_source.py) uses the deposited Level 1 wiring
identified below. The [predictor](phase_transfer.py) uses only
[phase increments and log visibilities](phase_records.json) and
[weights](phase_filters.json) fitted to calibration responses.
It has two initial phase increments from pair 25–66 and no visibility
from that target. Mixed calibration stops at lag 513. Both receivers
predict a mixed response at lag 537, distinguishing the orientation
that their separate hit probabilities cannot resolve.

| Source | Vacuum quadrature at 25–66, stop 32 | Changed preparation, same reading |
| --- | --- | --- |
| 1–3 | [0.953482, 0.953736] | [0.947033, 0.947287] |
| 10–11 | [0.953065, 0.954152] | [0.946617, 0.947704] |

The [enclosures](phase_prediction.json) include the whole range of
calibration errors at the stated 10⁻¹⁶ input precision. This is a
numerical experiment on computed probabilities under the common
occupation ceiling of one. The [independent check](test_phase_transfer.py)
computes the held and joint probabilities by normal-mode evolution
for both preparations. The chart calibration described below is
a separate check with different inputs.

## A receiver with one incident seam

[Sections 20.3–20.5](../../../../../paper/executable_observer_construction.pdf#page=69)
give the local construction and the limits of its use. The signal here
comes from the inherited c4 and c5 field on a held pair. The v4 motion
of a released stock does not run in this experiment.

**Which records enter?** On a fresh preparation stop at the receiver's
nth written visit, recording a binary phase or quadrature outcome.
The [input tables](probabilities.json) list their Born probabilities,
in that order, from preparation through successive stops. [History
inversion](history.py) uses the complex visibility at three consecutive
stops. Its logarithmic second difference cancels an arbitrary linear
phase. The result includes the imaginary part of the ordered electric
correlation. Applying this operation to incompatible sharp outcomes
from a single trial would be invalid.

**Which parts are archived?** The [chart and experiment data](history.json)
identify the four complete wirings of release `20261203-electric-seams-v1`,
seed `2026120113`. The SHA-256 of the [deposited index](../../../reciprocal_seam/runs/manifest.json)
is `dd98ef3fee08a642666aa16e93f2113458f986dc3bd88e3c99f010314e80107a`.
Each chart records its mounted manifest, archive and primary-row digests.
[The replay](receiver.py) checks both offers, both slots and the peer
array against the Collider. The phase histories are new simulations.
Use one of the reported strict addresses at a time, a fresh background,
a held pair and a continuing program of matched writes. A possible
address carrying no birth needs a fresh pair before it can serve as
this reader. A bridge and an isolated owner cannot supply the required
radiative signal.

**What can be checked independently?** For every non-bridge seam
the modular polynomial factors in the chart data certify that its time
history spans the whole free field on that finite chart. The first
level also has a direct finite-field rank test on every seam at a
different prime. Pair 1–3 and pair 10–11 each predict the 32 stops
of pair 25–66. Only the wiring and field step calibrate the linear
transfer coefficients. [The clock calculation](local_clock.py) uses
the source probabilities alone to estimate [the signal frequencies and
reference modular gaps](local_clock.json). The reference is a separate
calibration run. The numerical residuals concern computed probabilities
with exact settings, before shot noise or clock uncertainty.

**How many trials?** [The joint estimate](pool.py) uses 26 selected
stops across both source pairs to predict the visibility on 25–66 at
stop 32. The [binary hit counts](pool.json) are synthetic binomial
samples, with 180,800,030 trials for each preparation. Each row lists
the plus-port hits for the phase and quadrature settings. The simultaneous
99% intervals for sampling error are [0.95306, 0.97484] on the vacuum and
[0.89280, 0.91508] on the calibration. This calculation assumes exact chart
coefficients and repeatable preparations. The intervals do not cover
instrument drift. The regression test replaces both held probabilities
with 1/2 and checks that neither prediction changes.

**What can one trial add?** [The repeated pointer](sequence.py)
uses four visits of the same pair in a trial. It accounts for
measurement back action. [The complete probability tables](sequence.json)
are ordered lexicographically with the plus port first at each visit.
The first two visits enter on the left of the field density operator,
the third visit is read and summed, and the fourth enters on the right.
The code computes the complete probabilities by expanding both word
histories. The inverse comparison uses only the probabilities, known
charge and commutator phases. Two preparations with matched first and
second moments give distinguishable results. Arbitrarily long repetition
and adaptive axes are extra bookings. The proof supplies no uniform cost
of recovering an arbitrary field comparison.

**Where does the 3+1D limit apply?** [One regular receiver](one_seam.py)
uses a temporal filter of its own seam covariance, assigning separated
intervals to the angular channels of the Maxwell comparison. The
[calculation](one_seam.json) retains the correlations of every pair
of intervals. Its frequency integral covers 0 to 24 in the rescaled
units with a squared aperture exp(−k). The code integrates the
triangular lattice density by conditioning on the first edge phase.
For independent primitive phases u and v the symbol is
8 − 4 cos²(u/2) − 4 cos(u/2) cos(v−u/2). Solving for the second
cosine leaves a square root with the two roots in `density`. The
change of variable from cos²(u/2) to the sine squared of an angle
removes both endpoint singularities below the saddle at eight.
The test compares an integral of this density to direct two-dimensional
quadrature. This is a calculation on the regular planar limit.
The four archived enrolments prove no homogenization theorem.
The windows require a growing history. Their assignment to directions
is an instrument convention and does not measure physical incoming
bearings.

## When some gateways stay closed

[Sections 20.10 to 20.14](../../../../../paper/executable_observer_construction.pdf#page=85)
derive the response on the merged chart. For independent endpoint offers
the squared speed relative to full enrollment equals the reciprocal
relative conductivity of the enrolled honeycomb. It is at least
73472/50625. The [refinement theorem](../../../../../paper/executable_observer_construction.pdf#page=89)
also applies to deterministic sequences with the specified local
pattern frequencies and bounds on the missing clusters. We have no
proof of these assumptions across levels for the fixed pseudorandom seed.

**The archive.** The [enrollment check](merged_chart.json) rebuilds
five charts for observer 0 and verifies every first version against
the registered journal. On Level 8, 64,956 of the 1,307,271 members
lack a local transverse address. All are within eight enrolled links
of a reader. This checks reachability. The sealed journal carries
no subsequent detector outcomes.

**A separate wave experiment.** On that wiring use the declared
free Gaussian preparation, the phase readers on repeated preparations,
a modular reference and matched local counts. The [response generator](merged_source.py)
evaluates the exact phase-response formula by recurrence with floating
point arithmetic. [Its outputs](merged_counts.json) are expectations
on new preparations, with no finite-shot experiment. Two teams use
disjoint groups of ten apertures to set the scale. [The estimator](merged_sky.py)
predicts a three-component comparison before reading its held values.
At width 12 the [largest errors](merged_response.json) are 0.00833
and 0.00476, against 0.21869 for the full-enrollment calibration.
The comparison includes all mixed terms. The angular rule and delay
convention are instrument choices. The [independent chart and staggered update](check_merged.py)
give the [same readings](check_merged.json) to within 5.2 × 10⁻¹⁴.

**A low-frequency test.** Allowing absolute error 10⁻⁵ in the
binomial averages and accounting for all omitted lags gives at least
36% of each normalized response below 1/12 radian per matched write.
This finite bound uses the same free evolution on both sides. A
physical energy threshold also needs a clock calibration. The dilation
argument in the paper excludes a positive mass gap for the exact
Maxwell limit. The [Yang–Mills argument](../../../../../extra/yang_mills_gap_clay_problem.pdf)
requires an interacting theory and a bound uniform in physical units.

**One growing patch.** [Proposition 20.21](../../../../../paper/executable_observer_construction.pdf#page=93)
assigns both polarizations of a refining sky to angular filters of one
surface patch. For each observer the map is fixed across all
refinements. Two translated apertures have identical separate
distributions. Their [mixed readings](merged_overlap.json) distinguish
them until the observers align their centres. The receivers must
have the specified reports and common calibration. This construction
does not derive physical bearings or a unique spatial geometry.

With release `20261203-electric-seams-v1` mounted, reproduce the
Level 8 follow-ups and archive checks from the repository root.
The [chart file](merged_chart.json) records the SHA-256 of the
index, mounted Level 8 manifest and individual files. The
independent check imports the Collider chart at the revision below.
The ordinary tests use the small stored archives and the deposited
Level 8 comparisons without the external disk.

```sh
m=model.candidate_laws.reciprocal_seam_v4.research.conformal_path
out=$(mktemp -d)
python -B -m "$m.merged_chart" > "$out/merged_chart.json"
python -B -m "$m.merged_source" > "$out/merged_counts.json"
python -B -m "$m.merged_sky" > "$out/merged_response.json"
python -B -m "$m.merged_overlap" > "$out/merged_overlap.json"
python -B -m "$m.check_merged" ../large-defect-collider > "$out/check_merged.json"
```

The estimator and independent check read the deposited counts by
default. Compare regenerated counts to the deposit before interpreting
numerical differences.

## Local histories, shared readings and a clock from the signal

[Sections 20.15 to 20.18](../../../../../paper/executable_observer_construction.pdf#page=95)
treat the partially enrolled surface. A station uses the three
outward self readings on one triangle. Two independent components
suffice in the indicated limit. Their self matrix calibrates the
amplitudes. A mixed matrix at two filter widths identifies the
relative frame and a squared surface separation. The construction
requires the declared free field, repeatable phase measurements,
matched writes and an angular convention. It gives a positive
fraction of usable readers in each qualifying box, allowing an
exceptional fraction that tends to zero. A specific triangle can
be blind. Receiving another station's comparison requires delivery.

**The prediction.** In [the Level 8 experiment](../../../../../paper/executable_observer_construction.pdf#page=100)
A is 65534, B is 61928, C is 63016 and D is 64803.
[The preparation](local_pairs_source.py) uses the first base triangle
to choose stations. Its [phase increments](local_pair_phases.json)
are simulated expectations conditional on the archived wiring. The
file includes the SHA-256 digests of the index, run manifest and
source files. [The estimator](local_pairs.py) reads the four self
series and five mixed series AB, AC, AD, BC and BD. It determines
the displacement of C from D up to sign, without any input position
or wiring. [The withheld comparison](local_pair_readings.json) at width
24 gives a maximum discrepancy of 0.0284 or less across all four
entries at 0, 59 and 88 writes. At the narrowest width, predicting
zero wins. A separate comparison with E at 65430 tests alignment of
nearby observers. Agreement concerns the same linear fluctuation
only where the mixed readings support it.

[Interval arithmetic](local_pairs_bound.py) propagates a conditional
error of 10⁻¹² in each normalized increment through both inverse square
roots, the distance and orientation estimates, the prediction and the
held response. At width 24 the errors are then bounded by 0.031, 0.020
and 0.046. These assumptions concern the input precision, with no
finite-shot claim. A [direct unit kick](check_local_pairs.py) on the
independent Collider chart checks the four withheld phase series for
1,538 increments each. The [numerical differences](local_pair_check.json)
are below 4.8 × 10⁻¹⁴ before filtering.

**Which clock?** [Proposition 20.26](../../../../../paper/executable_observer_construction.pdf#page=102)
uses the algebra generated by the last two differences of the
electric reading on slot zero. The restriction of the Gaussian signal
vacuum to this algebra is faithful when two distinct frequencies
are visible. The [clock calculation](write_clock.py) takes only the
self series on that slot. [The enclosures](write_clock.json) separate
C's modular interval per write from D's. Updating the pair with each
write is essential. Repeating one pair's modular rotation gives a
wrong correlation at the second write. Calibrating a modular group
on the whole history requires a different reference.

**How low are the visible frequencies?** [Proposition 20.27](../../../../../paper/executable_observer_construction.pdf#page=104)
uses only self readings at widths 12, 24 and 48. For each of the
five stations and every nonzero real combination of its two slots,
the width 24 response has more than 5% of its weight below 1/48
radian per write. Over 70% is between 1/200 and 1/24. The
[interval check](local_pairs_bound.py) covers the input and truncation
errors. The continuation to arbitrarily small physical energies is
a theorem for the free sector under the stated refinement conditions.

With the registered release mounted, regenerate the phase series and
check the deposited series against the Collider. The other three
commands use the deposit and need no drive. Install the model test
requirements including python-flint for the interval checks.

```sh
m=model.candidate_laws.reciprocal_seam_v4.research.conformal_path
out=$(mktemp -d)
python -B -m "$m.local_pairs_source" > "$out/local_pair_phases.json"
python -B -m "$m.check_local_pairs" ../large-defect-collider > "$out/local_pair_check.json"
python -B -m "$m.local_pairs" > "$out/local_pair_readings.json"
python -B -m "$m.local_pairs_bound"
python -B -m "$m.write_clock" > "$out/write_clock.json"
```

## Reproduce the comparisons

Run from the repository root with the model test requirements. The Collider
checkout used here is `ad170811639bb1f369bb74827c2550d2d5bde2b7`.
[The exchange columns](columns.json) contain the engine SHA-256.
The release angle comes from [the v4 generator](../../dynamics.py).
The chart check uses the Collider vacuum calculation. The one-receiver calculations
below reuse the deposited wiring. The earlier path and surface tests
use fresh preparations. No laboratory measurements enter.

```sh
d=model/candidate_laws/reciprocal_seam_v4/research/conformal_path
m=model.candidate_laws.reciprocal_seam_v4.research.conformal_path
node "$d/collider.mjs" ../large-defect-collider
python -B -m "$m.exchange"
python -B -m "$m.currents"
python -B -m "$m.surface" ../large-defect-collider
python -B -m "$m.sky"
python -B -m "$m.record"
python -B -m "$m.comparisons"
python -B -m "$m.local_clock"
python -B -m "$m.pool"
python -B -m "$m.sequence"
python -B -m "$m.one_seam"
python -B -m "$m.colour_sky"
python -B -m "$m.curvature_history"
python -B -m "$m.phase_source"
python -B -m "$m.phase_transfer"
python -B -m "$m.sphere_history"
python -B -m "$m.check_full" ../large-defect-collider
python -B -m "$m.boundary_records"
python -B -m "$m.boundary_pointers"
python -B -m pytest -q -W error -o consider_namespace_packages=true "$d"
(cd Lean && lake env lean "../$d/Checks.lean" && lake env lean "../$d/History.lean" && lake env lean "../$d/Returns.lean" && lake env lean "../$d/Scaling.lean" && lake env lean "../$d/RepairComparison.lean" && lake env lean "../$d/RecordHeat.lean" && lake env lean "../$d/LocalGap.lean" && lake env lean "../$d/SharedHistory.lean" && lake env lean "../$d/MergedLimit.lean" && lake env lean "../$d/IncidentFrames.lean" && lake env lean "../$d/SeparatedRepair.lean" && lake env lean "../$d/ConditionalRepair.lean" && lake env lean "../$d/ObserverDerivatives.lean" && lake env lean "../$d/TransportedAperture.lean")
```

[Checks.lean](Checks.lean) verifies the finite contact polynomial, the
two-order identity on real and imaginary coordinates, the tetrahedral
delay inverse and the inequality excluding a Maxwell gap. [History.lean](History.lean) checks the finite polarization,
second difference, third seam and normalization identities.
[SharedHistory.lean](SharedHistory.lean) checks the phase response,
filter residual, scalar projection bounds, moving reference, row
reconstruction by induction and the reflection sign.
[MergedLimit.lean](MergedLimit.lean) checks the finite speed, response
and low-frequency inequalities in the [merged chart proof](../../../../../paper/tex_fragments/RECIPROCAL_SEAM_MERGED_LIMIT.tex).
[IncidentFrames.lean](IncidentFrames.lean) checks the cutoff identity,
the two-width inversion, the reference observer calculation and the
second-lag clock comparison. The [local reader proofs](../../../../../paper/tex_fragments/RECIPROCAL_SEAM_LOCAL_FRAMES.tex)
give the analytic and observer hypotheses.
The continuum arguments are mathematical proofs in the
[path section](../../../../../paper/tex_fragments/RECIPROCAL_SEAM_CONFORMAL_PATH.tex),
[surface section](../../../../../paper/tex_fragments/RECIPROCAL_SEAM_SURFACE_SKY.tex)
[one-receiver section](../../../../../paper/tex_fragments/RECIPROCAL_SEAM_ONE_RECEIVER.tex)
and [shared histories](../../../../../paper/tex_fragments/RECIPROCAL_SEAM_SHARED_HISTORY.tex).
The [gap comparison](../../../../../code/yang_mills/one_lag.py) uses
real-time correlations on a calibrated positive-energy branch.


To regenerate the level data with python-flint from the model test
requirements, write a fresh output directory. Add `--mounted` when the
release disk is mounted to verify all four separate run manifests.
Without it the code checks the deposited copies and omits only the
mounted manifest fields.

```sh
out=$(mktemp -d)
python -B -m "$m.receiver" ../large-defect-collider --output "$out"
```

## A third translation from the surface field

**The 2+1D surface CFT supplies two comparisons of exactly the dimensions needed at a plane in a 3+1D free scalar field.** [Theorem 20.5 in the construction paper](../../../../../paper/executable_observer_construction.pdf#page=70) derives the translation. The triple test below concerns an unfiltered patch. [N.177–N.183](../carrier_motion/RECONSTRUCTION.md#one-surface-history-and-the-growing-ball) show how to filter the completed comparisons on one patch, recover a sphere of bearings and reconstruct the field on an observer's causal diamond. The [Level 1 test](../carrier_motion/sphere_band.json) compares both ideal fields to the same measured phases.

### 2a · What do the observers compare?

Start from clocked signed differences on regular patches away from the pentagons. Use a growing regional reference for the scalar φ of dimension 1/2. The [surface calculation](surface.py) takes the planar limit before sending the physical lattice spacing to zero. The clock counts the participants' written records with the specified correspondence and modular calibration on complete oscillator modes. This is a conditional continuum reading in the prepared face vacuum. The global vacuum of the compact polyhedral sphere need not have the same correlations.

[Behan, Di Pietro, Lauria and van Rees](https://arxiv.org/abs/2009.03336) give the possible boundary modes for a free bulk scalar. [Dütsch and Rehren](https://arxiv.org/abs/math-ph/0209035) give a spectral reconstruction using generalized free fields in AdS. The OPH question is which measured quantities have the required spectra and which independent comparison can reject the proposed identification.

* On each patch use the square and the fourth power of the same field. Subtract the local vacuum contractions before removing the resolution. Multiply the results by √2 and 4π/√3. Call the readings A and B. Their scaling dimensions are one and two. The cross comparison vanishes. The relative gain can be checked by comparing B with the transverse planar derivative of A across a fixed separation.
* At measured frequency E and planar momentum p the spectra are 1/q and q for q² = E² − |p|² > 0 in the paper's measure. Each elementary wave gives q = 0. Adding planar waves gives a continuum of q. The ratio of the two spectra gives q².
* Ask for a continuous real two-channel translation preserving the comparisons at each frequency, with B the derivative of A at the origin. This choice fixes the generator. The translated reading is cos(qz) A + sin(qz) B/q. The two correlations add to cos(q(z−z′))/q. Using only A leaves a reflected image at z+z′.

**When is B forced?** Require a nonzero infinitesimal operation built from constant-coefficient derivatives of these two readings, acting as a surface Lorentz scalar of scaling dimension one with no extra scale and preserving the two-point comparisons. It can send A only to a multiple of B. A single derivative of A would carry an index. Covariance preservation fixes the other coefficient. The freedom left is the choice of unit and sign. Allowing an extra length L changes this conclusion. The rate multiplier (1 + L²q²)/2 matches at Lq = 1 but gives a normalized negative curvature of 25 in the displacement variable z/L at Lq = 2, compared with 4 for the scale-free translation. Closure on these two readings and the physical selection of the operation remain assumptions.

The [calculation](normal_translation.py) sums two and four planar momenta. The [eight probes](normal_translation.json) use two scrambled quadratures with separate seeds. With 262,144 samples per branch the largest error is below 0.000151. For opposed and equal settings at depth 3/4 the expected normalized readings are 4/13 and 1. The square alone predicts 17/26 for both. [Tests](test_normal_translation.py) integrate the frequency directly, count the Gaussian pairings and check the angular moments. [Lean](NormalTranslation.lean) checks the generator, the cancellation and the finite identities.

### 2b · What spacetime does that establish?

The same surface time and the three translations give the 3+1 dimensional massless scalar two-point function. Its null cone and covariance supply a test for distance and bearing. One construction of the full free CFT uses sums over N mutually receding patches divided by √N, after the fixed-N patch limit. Connected comparisons of order r scale as N^(1−r/2). At finite N a decisive test is the derivative of the triple under a common displacement. On an equilateral triangle of side one the normalized value is 6√(3/N), where translation invariance would require zero. An unfiltered lone patch fails this test. This excludes this specific identification at finite N.

The [mark experiment](../carrier_motion/README.md#depth-from-surface-records) uses the correlations as a ruler. With a [fixed terminal reply](../carrier_motion/README.md#depth-from-a-fixed-reply) two receivers infer depth from planar comparisons. A [common colour filter](../carrier_motion/README.md#a-distance-from-one-common-colour-filter) selects the common-side reading on the specified pilots. In a separate experiment [six arrival frequencies](../carrier_motion/README.md#six-arrivals-for-position-and-velocity) recover position and velocity without a location setting. The calibration of the regular patch on that survey, a length unit shared with independent signal delays and the relation between the mark and field clocks require further evidence.

On [two independent releases](../carrier_motion/README.md#two-marks-and-two-receiver-centres) the probability of an alternating pair of marks against a pure probe gives a positive affine function of its direction. The measured ratio between pairs supplies a three-dimensional hyperbolic distance. Using those probabilities directly as the delays of the surface current fails the [order test](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.pdf#page=173) on six of nine releases. A calibrated relation between the two clocks remains open.

A Lorentzian 2+1 dimensional surface has the dimensionality of [AdS₄/CFT₃](https://arxiv.org/abs/hep-th/9802150). The usual [dS₄/CFT₃ proposal](https://arxiv.org/abs/hep-th/0106113) has a Euclidean boundary. The construction here uses a surface history. The [absolute clock and gain test](../carrier_motion/README.md#the-view-from-inside) decides more than the light cone can.
