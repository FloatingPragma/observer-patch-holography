# A local volume and a tagged track for the particle team

[Predict the steps from the surface signs](rail_space.md) · [Interference and the G clock](rail_transfer.md)

[Recover the monitored paths from angular measurements alone](rail_history.md) · [Mean motion without intermediate records](rail_tomography.md)

**Two independent surface readers locate a single released charge in eleven places.** After matching four places, their reconstructions agree on the other seven. In the monitored sample, G → B → A → J occurs 65,236 times in 4,194,304 trials. The three steps enclose a tetrahedron of volume .0783714 in the material units. The trial also tests whether the same distinguishing feature survives the journey.

[Reader](rail_reader.py) · [Positions and velocities](rail_motion.json) · [Continuum prediction](rail_volume.md) · [Spacetime paper, N.269–274](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.pdf#page=508) · [Finite identities](RailMotion.lean)

## What the catalogue can use

| Question | Established here | Condition on reuse |
| --- | --- | --- |
| 2b · Where? | Either receiver reads all eleven locations. Both recover a range, a unit bearing away from the origin and a position. | Use the measured polarization ruler on the ten registered links. Proper light range is open. |
| 2a → 2b · How fast? | The unmarked mean displacements span three dimensions. All ten secant velocity intervals agree after rotation or reflection. | Use the specified modular oscillator. Dates for a marked route require matching to unmarked clock replicas. |
| 2a · Which excitation? | A terminal polarization challenge identifies a transported tag. The apparatus can overturn the tag without moving the charge. | The release has one positive charge. A substitution with exactly the same responses is indistinguishable. |
| 1 → 2a · How stable? | Repeated exchange and position-only instruments preserve the tag on every outcome of nonzero probability. We varied the launch home, tag and intermediate monitoring. | Closed single-positive evolution and a product launch. No species lifetime, unprepared production rate or persistence under arbitrary repairs follows. |

Use the [separate many-body experiment](../../openwave/ELEVEN_HOMES.md) for a different inventory. A receiver bin here cannot identify a neutral or distinguish several equal charges. Avoid joining terminal records from separate releases into the history of one individual.

## Read a measurement

From the root of this repository, the first command reads a pair of signed millionth-unit bins at the third field write. The second checks and displays a recorded path. Other four-letter routes starting at G can be queried in the same sample.

```sh
m=model.candidate_laws.reciprocal_seam_v4.research.carrier_motion
.venv/bin/python -B -m "$m.rail_reader" --bins -240055 -133059
.venv/bin/python -B -m "$m.rail_reader" --route GBAJ
```

The two bins identify J, home 1597177432. In P's frame the coordinates are (1.447214, −.723607, .525731). The range is the Euclidean norm. The bearing is the direction divided by that norm and is undefined at the origin. The reader checks the registered inputs, requires the paired reports to agree, matches the two intermediate electric records against the local sightings and checks that the requested route occurs. The route option reads tag 1. The bins option assumes the specified preparation and a common stop. Agreement of two numbers cannot verify the preparation.

The underlying reconstruction is in [rail_motion.py](rail_motion.py). For a single receiver call `calibrate` on link endpoints, reverse pilots and polarization counts, then `locate` on a signed bin. No sharp forward table or coordinates enter these functions. The report holds both frames, the transformation `x_Q = x_P @ orthogonal + translation`, the full range matrix, the two clock readings and the secant intervals. Coordinates in the canonical frame of [the volume test](rail_volume.json) differ by a rigid transformation.

## 2a · What reaches each receiver?

Release `20261203-electric-seams-v1`, `level202-r3000`, seed 2026120202. The mounted manifest SHA-256 is `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. The archive supplies contacts, port and priority information. Every new launch, intervention, repeated sample and readout is a simulated v4 follow-up. The initial positive has charge one in thirds. Keep the exterior at G fixed even when the launch moves to J, adjusting the path fluxes. The launches supply no universal time origin.

| Main path | G | A | B | C | D | E | H |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Home | 1597177767 | 1597177764 | 1597177784 | 1597177736 | 1597177739 | 1597177737 | 1597177742 |
| Extra contact | | J | K | | L | F | |
| Extra home | | 1597177432 | 1597177787 | | 1597177738 | 1597177414 | |

Use GABCDEHJKLF. G and H are X and Y in the [seven-site trial](seven_clock.md). The [electric chart comparison](eleven_chart.md) puts F before J. Match by home key. Enrolling the four branches changes the dynamics. The seven-site clock rate does not transfer.

Each completed material return uses the five registered matchings. On fresh copies, stop after zero to ten returns. The stop supplies a sharp electric placement. Park the charge, set the magnetic difference to zero and read the electric difference from the blank. P reads 1597177765 towards 1597177786 and Q reads 1597177412 towards 1597177456. Each receiving team also has access to the calibrated angular comparisons at its assigned ends of the links.

In the [reverse calibration](rail_signals.json), illuminate the receiving seam e with the local magnetic difference \( -C^\top e/3 \), where C is signed face incidence. Start with zero electric difference. Sum successive replies on the path links from G to the trial location, with a minus sign. The symmetric forward operator has first two values \(I,I-L\), with \(L=CD^{-1}C^\top/9\) and D the face areas. The reverse replies are successive differences of this operator applied to e. Hence the sum predicts the forward answer even before looking at the forward readings. At write n on a path of d edges allow \((nd+1)/2\) millionth units including rounding. Neither earlier single reading resolves everything. The third intervals have minimum integer gaps of 1,355 and 2,041. [Five main pilots](rail_chart.md) suffice. The [independent face computation](../../openwave/row_27/rail_match.md) checks all 126 signed entries through three writes.

## 2b · Where does depth enter?

The angular comparison uses twelve choices of launch polarization. At each assigned end, on separately stopped copies, count a miss, either circular answer or a residual detection. Conditional on detection take the signed contrast, reversing the head convention. The four allowed responses are \(\pm1,\pm1/\sqrt5\). Dividing the twelve-component row by two gives a unit step. This normalization uses [the rank-three port Gram identity](../../../../../Lean/Screen/PortGramRepairBand.lean). The measurements decide which steps occur and whether the three directions are attained.

Each team adds its own steps on the path from G. The squared norm of the difference between two such sums defines the material range squared. The seven main locations span a plane. On the raw angular data, after projecting away GA and AB, every product of branch residuals lies between .158 and .395 including uncertainty. This [relative sign check](rail_chart.md) does not require rounding to the angular alphabet. In three dimensions the branches share one side. Averaging opposing end records first would erase the height.

P builds a frame from G,A,B,J and Q from H,E,D,F. The first four matches G,A,B,J determine a unique orthogonal map and translation. All further sites agree within numerical error. The largest mismatch between independently recovered mean positions is .000178 rounded up, below the simultaneous radius .001268 per team. Both least singular values of the ten displacements from launch exceed .111 after errors.

The [clock comparison](rail_clock.md) uses separate P and Q samples, only asking about the return to G. It gives .090714 to .092503 modular units per return on a selected oscillator. An independent faster line checks the ordering and excludes extension at this rate to all modes. The first unmarked mean speed lies between 7.01 and 7.21 material units per modular unit. For the marked path, conditional on common triggers, the last signed normal velocity in P lies between 5.62 and 5.86. The longest ten-stop window lasts about .916 of this modular unit. The field writes during readout have their own clock.

A first response on [four branch pairs](rail_light.md) contradicts constant-speed flight on this ruler even with unknown fixed endpoint delays. Shared faces account for the two prompt responses. A nonlinear delay convention fits all 121 windows. Proper range and a conversion to seconds need an additional comparison.

## 1 and 2a · What preserves identity?

On the ten-link tree the charge location determines the electric readings at fixed exterior. The tags 1, 2, 3 have equal charge and exchange price. Every matched gate therefore acts by the same matrix K on positions for each tag. Every position-only instrument has the same property, including choices made after previous outcomes. On each recorded branch a product input \(a\otimes w\) becomes \((K a)\otimes w\). Induct over any finite history, applying the next matrix. This is the [lifetime lemma](RailMotion.lean). A preparation correlating the initial tag with position could give a conditional change by selection.

The [tag records](rail_tags.json) check all attempts. For launches at G or J, mark both intermediate positions or leave both unread. The marks use ideal placement projections preserving internal polarization. At visit three the external receivers read their own bins and a separate terminal instrument asks for the original tag. In each setup use the three basis tags and two superpositions \((1+2)/\sqrt2,(2+i3)/\sqrt2\). All \(2^{22}\) trials per setting pass. A phase reversal of colour 2 leaves every position probability fixed and changes the fourth challenge from perfect agreement to zero. By contrast, monitoring changes the J frequency by .09947 on tag 1 from G while preserving the tag. The trajectory depends on the instrument.

Even treating the intervening action as an unknown trace-preserving quantum channel common to the five challenges, the five successes bound loss for any pure tag by .000089. Projecting the same norm bound onto the GBAJ branch gives conditional loss below .00726. [N.272](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.pdf#page=511) gives the derivation with finite errors. This assumes trusted preparation and readout. Across all the tag, survey, position, clock and [surface-product](rail_volume.md) samples the stated union bound is below .003, conditional on the simulated probabilities and calibrations.

## Replay

```sh
k=model/candidate_laws/reciprocal_seam_v4/research/carrier_motion
m=model.candidate_laws.reciprocal_seam_v4.research.carrier_motion
for x in rail_motion rail_volume
do
  .venv/bin/python -B -m "$m.$x" | cmp - "$k/$x.json"
done
.venv/bin/python -B -m pytest -q -W error -o consider_namespace_packages=true "$k"/test_rail*.py
```

[Independent dynamics and reader tests](test_rail_motion.py) · [Surface product and mode tests](test_rail_volume.py) · [Separate clock counts](rail_lags.json) · [Two receiver records](rail_signals.json)
