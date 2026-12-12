# Can a compact source turn a passing beam in an empty exterior?

**For the tagged field signal on this regular chart the direct effect falls faster than every inverse power of the impact parameter.** This remains true for repeated source exchanges at bounded total exposure per pitch, even when the earliest possible signal through the source has already arrived. The calculation allows the source stocks to move. It is an exclusion for the specified pilot, field and readout. It gives no bound on other clocks, other physical range calibrations or an occupied exterior.

[Proof at finite exposure](LIMIT.md) · [Numerical replay](beam.py) · [Records](readings.json) · [Independent checks](test_beam.py)

## What the observers do

Use the [90-word matched source](../medium/autonomous/NOTE.md#the-observer-comparison) at A. The higher opening and its reference have the same sharp probabilities. Their independently measured work contrast is 0.686764646 in the exposure hand. Keep the joint minimum fields and c5 reference. Average the six rotations. From launch, expose all contacts at the same rate per field comparison. Outside A the background is upper singles. There is no material strip and no prescribed change of field weights.

On the regular triangular face chart, the sender is at $(0,0)$, the receiver at $(0,\sqrt3 R)$ and A at $(-R,\sqrt3 R/2)$ in Cartesian pitch units. At launch add a signed coherent electric circulation pattern $C f/h$, with $h=1/3$. Its two quadratures on separate copies are the real and imaginary parts of
$$
 f(x,y)=\exp[-(x^2+y^2)/(2R)+1.2 i y]
$$
inside graph radius $R/2$ of the sender, zero outside. This prepared pilot leaves charge unchanged. Use opposite signs to identify the signal. Observers read the signed magnetic means $-B$ on the central face and one neighbour on each side along the horizontal axis. Time is each observer's paired c3 count from launch. This tests transmission in that calendar. No local material clock is added to the exterior.

At the central face the blank packet at small polar angle $\vartheta$ acquires the relative transverse phase $1.2\vartheta$ per pitch under the tilt calibration. Let $m$ be the central blank trace, $v$ its variation and $v_\pm$ the variations at $x=\pm1$. The incident beam is symmetric. On counts $4R$ through $6R$ take the first moment of $|m|^2$ and the transverse phase gradient. Their derivatives are
$$
 \delta t=2\operatorname{Re}\langle(n-\bar n)m,v\rangle/\|m\|^2,\qquad
 \delta\vartheta=\frac{\operatorname{Im}\langle m,(v_+-v_-)/2\rangle}{1.2\|m\|^2}.
$$
A calibrated phase tilt gives its signed angle in this linear detector. A constant gain gives neither delay nor tilt. Other changes of shape can affect the readings.

## The causal path is open

In the [short chord test](../all_contacts/README.md#does-the-direct-pulse-change-away-from-the-source) the direct lobe ends before a signal can go via A. Here even the sender's **central face** lies only $3R/2$ graph steps from A and A lies the same number from the receiver. The two charged bond centres and the side detectors add at most four comparison steps to this path, shorter than the first time used at the tested radii. The source receives nonzero pilot amplitude. Causal separation of the instruments cannot explain the suppression.

For the finite replay take the source-rate derivative at zero and the small signed pilot derivative. Write $U_n=h\sum_{j<n} E_j$ for the incident integrated field. The [charged visibility calculation](../medium/NOTE.md#what-light-measures) gives the current derivative on either active bond as $4^2\Delta D_e U_{n,e}/18$. Each contributes half the signed work. All other contacts have either zero write or no opening partner at one exchange. This derivative therefore includes every contact. Propagate the currents from the actual bond positions, with no substitution of a central point. The [test](test_beam.py) recomputes the first experiment by direct evolution on a padded torus.

The table gives the maximum absolute incident $U$ on the active bonds and the norm of the three received changes divided by the norm of the three blank traces, per unit exposure rate. As controls move the same source to within two pitches of the beam axis on either side. The last column uses the left control.

| $R$ | Incident at A | Relative change | Relative change near axis |
|---:|---:|---:|---:|
| 12 | 0.151 | $1.16\times10^{-4}$ | 0.0244 |
| 28 | 0.0113 | $2.78\times10^{-6}$ | 0.0175 |
| 52 | 0.000738 | $1.02\times10^{-7}$ | 0.0133 |
| 84 | 0.0000252 | $2.26\times10^{-9}$ | 0.0106 |

At 84 the two near-axis trials have centroid derivatives of $-0.002901$ and $-0.002902$ comparisons and angular derivatives $+0.0001445$ and $-0.0001445$ radians. The controls resolve both signs. The tiny distant angles at the largest radius are near numerical precision and do not establish a sign. The [proof](LIMIT.md) gives the asymptotic limit independently of those numbers. These are simulated means with no sampling resolution claim.

## Which inference changes?

The source may have sent radiation or changed the statistics of the incoming blank. The free field step still passes a separately tagged coherent signal linearly. A nonlinear exchange can sense it only where the signed pilot and an exchange overlap. For the passing beam, this overlap is exponentially small on all the source histories of appreciable weight. The proof also covers a family going to long wavelength with a beam narrow relative to the impact parameter.

Thus this particular direct route cannot supply a power-law exterior delay and turn on the registered field comparison counts. In particular, simply following more cuts of the [OW-28 advancing front](../../../../row_28/vacuum_source/front/README.md) does not identify their weights with proper areas or provide the common null geometry. That theorem uses the optical shape and physical transverse geometry of the same sheet. A response of the [cold material receivers](../medium/autonomous/flight/NOTE.md), a change of the physical clock or a different measured light channel has separate premises. This exclusion does not decide those comparisons.

From RER run

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_27.phase_source.stationary.direct
python3 -B -m "$m.beam" --verify
python3 -B -m pytest -q -p no:cacheprovider -W error "${m//.//}"
~~~
