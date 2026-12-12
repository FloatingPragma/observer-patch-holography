# Can the five light ports set the contact clock?

**The first magnetic marks fail two independent checks.** Their times do not give the chords of a small flat ball. The source clock and a separate hand also give different exposure readings between those marks. This excludes the tested conversion of first arrivals to proper exits. A proper clock and ray assignment on the same region remains open.

[Measurements](readings.json) · [Calculation](measure.py) · [Independent checks](test_exit.py) · [Geometric and scalar bounds in Lean](Rays.lean)

## One prediction before selecting a clock

For the [two changes of the five-owner source](../../NOTE.md) the [contact clock](../NOTE.md) predicts a mean
$\langle u_+u_-/u_R\rangle = \log(3/2)/\pi=0.12906355241\ldots$
if the physical time response has only the measured material term. The two $u_\pm$ are hand exposures over opposite first exits, and $u_R$ over a radius, all at the same local rate. The [Einstein paper](../../../../../../../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L4106) gives the geometric hypothesis. We test the existing five ports as candidate exits and face 0 as a candidate centre. We never adjust a rate to the predicted number.

Use the [signed field pilots](../../optical/measure.py) of the five contacts on owners 0, 256, 512, 768 and 1024. The readers 263, 519, 775, 1031 and 1035 compare their first magnetic marks at faces 5, 155, 291, 427 and 3 respectively. Use matched launch and blank copies and the c3 convention for pairing the comparison indices. A single unit write calibrates a contact. The centre pilot is the signed sum of the five writes around face 0 by linearity. A separate circulation on each outer face tests the inter-port claim. These are instrument calibrations. The centre pilot supplies no central observer.

The replay checks the complete Level 4 chart for release 20261203-electric-seams-v1, seed 2026120113, manifest SHA-256 dd98ef3fee08a642666aa16e93f2113458f986dc3bd88e3c99f010314e80107a. The first four comparisons are stored as exact rational numbers, independently checked by the Collider field step. Every nonzero entry has magnitude at least $31/10935$. A threshold of 0.001 separates the first marks at absolute error below 0.001. This bound concerns calibrated unit pilots.

| Launch | First nonzero comparison at the five ports in order |
|---|---|
| Centre pilot | 2, 2, 2, 2, 2 |
| 0–256 | 2, 3, 3, 3, 3 |
| Port 5 | 1, 2, 4, 4, 2 |

The other four contacts and ports give rotations. The self reading at one measures a response of the instrument. The range tests below use only distinct ports.

## Geometric control

Every pair of distinct marks from the same contact has total delay at least five. The direct mark between their ports takes at most four. The two rays therefore cannot form one straight chord through that contact on a common constant-rate calibration. Deducting a common one-comparison self delay would make the distances between neighbouring ports one and next neighbours three, violating the triangle inequality.

There is a quantitative test even without the contact locations. For five points in any Euclidean dimension let $s$ sum the squared distances between consecutive ports, $d$ between next neighbours. Then $8d\le21s$. For each coordinate take the five consecutive differences $a_i$. Expanding $\sum_i[2(a_{i-1}+a_{i+1})-a_i]^2$ gives $21s-8d$ in that coordinate. Sum over the coordinates. The [scalar proof](Rays.lean) also shows that altering every raw distance by up to ten percent cannot suffice. This rules out a flat interpretation with that error budget, independently of a common time unit.

Even allow each endpoint its own positive constant conversion $c_i$ and subtract a nonnegative endpoint delay $h_i$ from each leg of a reciprocal average. The proposed lengths are $n_{ij}(c_i+c_j)/2-h_i-h_j$. Sum the five triangle deficits $L_{i,i+2}-L_{i,i+1}-L_{i+1,i+2}$. All rate terms cancel, leaving $2\sum h_i$. Triangle inequalities force every delay to vanish and every consecutive triangle to be straight. Five nonzero successive segments cannot close that way in a convex normal ball. This concerns direct distances in the same geometry, with no reflection or route delay.

## Timing the marks

Use all ten distinct choices of two ports for each contact. The candidates below test the timing even without requiring a correct opposite direction.

| Proposed comparison | Individual values or bounds on $u_+u_-/u_R$ |
|---|---:|
| Neutral hand, one radian per field comparison | 3 or 4.5 |
| Charged hand at 13–15 with colours at 5, 10, 62 | 0.072982 or 0.109472 |
| Charged hand at 13–15 with colours at 1, 2, 62 | 0.021547 or 0.032320 |
| Earlier all-contact schedules, if a first-branch clock transfer and a diameter bound hold | below $1.4\,10^{-8}$ |

**Neutral hand.** Place an upper single and vacancy on 13–15, the first available nearest edge outside the ring and receiver apparatus under the recorded selection rule. Open only the hand contact there. Both orders have zero charge and the same load cost. Use the [optical survey's one-radian schedule](../../../../../../../row_27/pentagon_light/README.md) and [two quadratures](../../../../../../../row_27/charged_wave_ranging/clock_reader.py) on fresh copies. At nine checkpoints for each duration, use $2^{22}$ simulated draws per binary setting. The 72 banks give a simultaneous 99% interval from 2.97504 to 4.52767 for the full set of candidates, propagating the two- and three-comparison errors outwards. These hands replay the calibrated mark intervals at equal comparison counts. Their scheduling and the optical controls are supplied. Agreement on a comparison index alone would not establish this rate.

**Unassisted charged hands.** Use the [two existing 13–15 transitions](../../../../../../../row_27/phase_source/metric/README.md) on separate copies with the ten source words. These are candidate transfers of the phase angle itself. No material exposure is booked between their endpoints. Time the same intervals with the optical launch absent, retaining all ten word frequencies $1/10$. For clock charges $a,b$ in the two orders, source charges $q_i$ and owner inverse Laplacian $G$ the signed phase per comparison is

$$
 \nu_i=(a-b)^\top G(a+b+2q_i)/108.
$$

The mean over the ten words equals the blank rate since $\sum_i q_i=0$. The measured complex fringe at $n$ is the clock visibility times $\sum_i e^{in\nu_i}/10$. The table uses the magnitude of its angle for each interval. Both changes give the same readings because the source labels are retained and their sharp probabilities agree.

The two mean rates are $-0.02432720421$ and $+0.00718231593$. The first two words give an equal rate within each bank as in the earlier reflection test. For words 2 and 3, indexed from zero, the rates differ by more than 0.0021 on a coherence present in both changes. Both clock arms therefore cannot preserve a common waiting phase on that coherence. The mounting itself matters. Neither clock has an independent identification of its radian with the source exchange angle.

For an error check solve the dipole $e_{15}-e_{13}$ once with owner 0 grounded, rounding the potential at scale $2^{46}$. An integer residual $r$ bounds each edge error by $\|r\|_1/2^{46}$ by summing across a potential level set between the two endpoints. Every owner lies within 95 edges of ground. Since $a-b$ is three times this dipole and $\|a+b+2q_i\|_1\le24$, the rate error is below $4\,10^{-9}$. Independent solves check all forty full minimum fields. Every rate lies within 0.0026 of its mean. Up to three comparisons the fringe angle differs from $n$ times that mean by less than $10^{-7}$ radians. Indeed for $z=3(0.0026)$ the centered mean sine is bounded by $z^3/6$ and the mean cosine below by $1-z^2/2$. These are predictions for ideal means.

## Does the source itself time the marks?

Under free c2 waits the endpoint sign $Z$ commutes with every step. Its disagreement probability is exactly zero. The dressed swap $S$ gives a positive control. In the isolated exchange clock, $S$ commutes with the generator and a second parity measurement always agrees. Under the field wait it changes. For two, three and four steps the simulated disagreement probabilities are 0.016236, 0.024290 and 0.024902. Thus a mere rate reassignment cannot carry the isolated exchange dynamics of both observables through the free wait.

For the bound, the two swaps restore the opening labels, so only word probabilities enter. The [vacuum return factor](../../../../README.md) has magnitude $\exp(-q^2 D_n)$ for write magnitude $q$, with
$D_n=\sum_j d_j^2(1-\cos n\theta_j)$ for a unit displacement $d$. The replay includes longitudinal phases. For a lower bound on disagreement ignore all phases. Since $\cos\theta_j=1-\lambda_j/18\ge1/2$, the ratio $(1-\cos n\theta_j)/(1-\cos\theta_j)$ is at least 3, 4 and 3 respectively. In the [mode normalization](../../../../../../../row_27/pentagon_light/return_clock/path.py), $\Omega_j\le3$ and the squared face difference across a rim contact has area-weighted norm $6/5+1$. Thus $D_n\ge3(11/5)/(18\cdot36\cdot3)=11/3240$. Four of ten words write one, four write four, and two exchange quietly. Using $e^{-x}\le1/(1+x)$ gives a disagreement probability at least $76219/6940885>0.01$. The balanced sign separates the same fraction of each class, so restricting to its turning sector keeps this bound.

Finally include **all** source contacts on the [finite release schedules](../../../../RELEASE.md). Only the three swaps meeting the endpoint can fail to commute with $Z$. Hence $\|[H,Z]\|\le3$. With $N=2^{32}$ appointments over total exposure $t\le3.2$, the norm change up to comparison $n$ is at most $3nt/N$, even interleaving field waits. Initial sign projection gives disagreement probability at most $(3nt/(2N))^2$. If the [isolated hand law](../NOTE.md) transfers on $0\le u\le\pi$, that probability is $(2/3)\sin^2(u/2)\ge(2/3)(u/\pi)^2$. For $n\le3$ this gives $u<1.4\,10^{-8}$. Opposite first exits in one proper ball would satisfy $u_++u_-\le2u_R$, so the product divided by $u_R$ cannot exceed the larger exposure. This is a conditional timing bound for the observed early indices. It does not predict that a different launch during active release would keep the same indices.

A common conversion to seconds or a mass scale cannot change these dimensionless comparisons. A separately calibrated momentum standard would have to give the rate of **this** exchange between the same events. The [guide and mass standards](../../../../../../../row_02/OBSERVER_MASS_UNITS.md) concern other preparations. No choice among those conventions supplies the missing chord and clock comparison here. A different aperture, propagation marker or hand requires a new comparison.

## Replay

Run from the repository root with the sibling Collider checkout and research environment.

~~~sh
d=model/candidate_laws/reciprocal_seam/openwave/row_26/vacuum_release/resonant/modular/calibration/clock/exit
python -B -m model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.resonant.modular.calibration.clock.exit.measure --verify
python -B -m pytest -q -p no:cacheprovider -W error "$d"
f="$PWD/$d/Rays.lean"
(cd Lean && lake env lean -j2 -DwarningAsError=true "$f")
~~~
