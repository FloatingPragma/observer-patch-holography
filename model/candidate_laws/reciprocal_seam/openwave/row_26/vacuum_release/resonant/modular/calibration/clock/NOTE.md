# A contact clock for the five owners

One owner marks a label, lets a single contact turn, then checks the mark again. **The turning part of this clock has a measured modular rate of $\log(3/2)$ per unit energy in the exchange calibration.** It predicts both [changes of the five-owner source](../NOTE.md). It gives a test for the remaining conversion to a proper ball.

[Simulated probabilities](readings.json) · [Replay](measure.py) · [Independent checks](test_clock.py) · [Scalar implications in Lean](ContactClock.lean)

## Three readings with one sign

Use the [ten alternatives and their six coherent colour orders](../../../RELEASE.md) on owners 0, 256, 512, 768 and 1024. Keep the prescribed minimum fields and c5 vacuum. The uniform reference mixes the ten alternatives equally. Use the same two [stationary changes](../../virial/total/NOTE.md), with all sharp word frequencies fixed. The archive supplies the Level 4 wiring for seed 2026120113 from 20261203-electric-seams-v1. The replay checks the manifest SHA-256 dd98ef3fee08a642666aa16e93f2113458f986dc3bd88e3c99f010314e80107a and the archive hash. The observations below are newly simulated means.

On the directed pair 0–256 let owner 0 give sign $Z=+1$ to vacancy, lower and one colour called red. Give blue and green sign $-1$. Use the same analyzer at each rotated pair on fresh copies. During the test open just that contact, park the field advance, and let the electric write accompany the swap. The [independent exchange hand](../../../../README.md#what-is-measured-and-what-is-supplied) has flip probability $\sin^2(u/2)$, with exposure $u$ in the first half turn. The signal is timed on that hand. This procedure requires the indicated coherent sign operations on the local labels.

1. Measure only the initial sign and preserve coherences within each answer. At exposure $u$ read the sign again. Record the probability $d$ of disagreement.
2. On separate copies apply $(I+iZ)/\sqrt2$ or $(I-iZ)/\sqrt2$ before the exposure. Read the final positive probabilities $p_+,p_-$. Keep every outcome.
3. At $u=\pi/2$ set $A=2d$ and $R=p_+-p_-$. At the uniform opening the three probabilities are $1/3,2/3,8/15$. Thus $A=2/3$ and $R=2/15$. The ratio of the two nonzero frequency weights is $(A+R)/(A-R)=3/2$. This calibration uses no work, entropy or remote response data.

At the independent setting $u=\pi/3$ the predicted disagreement is $1/6$ and the signed difference is $\sqrt3/15$. The replay tests both laws at this setting on every contact, using each preparation's own quarter-turn readings. The zero setting checks the idle sign. No detector reads which of the ten alternatives was present.

## Why this sign, and what turns

The possible unordered pairs are colour–colour, vacancy–colour and lower–colour. A vacancy and a lower never meet on these openings. Ask that the sign separate the same nonzero fraction of every class, so that it can weigh a change on any contact without species-dependent gains. Splitting the three colours one against two separates two of their three pairs. Vacancy and lower must each be grouped with the lone colour to retain this fraction. This forces the choice up to sign and colour permutation among single-endpoint binary partitions. The tests enumerate all 32 assignments.

Write $S$ for the dressed swap. Identify the two field spaces of an unordered pair by its unitary electric write. Then $S^2=I$ and the material generator is $P=(I-S)/2$ plus a scalar load cost on that pair. The projection $D$ onto pairs of opposite signs commutes with $S,Z$. On its range $SZ=-ZS$. On its complement the sign stays fixed. The symmetrized sign product and signed response therefore satisfy

$$
 1-2d=1-\langle D\rangle(1-\cos u),\qquad
 p_+-p_-=\langle DS\rangle\sin u.
$$

Equal amplitudes of the six colour orders give $\langle D\rangle=2/3$ and $\langle DS\rangle=(2/3)\langle S\rangle$. For a quiet colour pair the two exchanged orders both occur with identical dressing. For a resonant pair the visibility is independent of the colour name. On leaving the ten words the other opening amplitude vanishes, but both final outcomes still enter the sign product. Thus the line's odd weight

$$
 p_{\rm line}=\frac{A-R}{2A}=\langle P\rangle
$$

recovers **all** of the odd reading, including the correct weighting of quiet contacts. Removing the zero frequency in the formula requires no discarded trials.

On the turning sector, $S,Z$ generate a two-dimensional matrix algebra with multiplicity. At the uniform opening reflection exchanges the two endpoint orderings and the preparation is real. Thus the normalized reference there has $\langle Z\rangle=\langle iSZ\rangle=0$ and $\langle S\rangle=1/5$. Its two-level density is $(I+S/5)/2$, with eigenvalues $3/5,2/5$. With $\beta=\log(3/2)$ it is exactly $\exp(-\beta P)/\mathrm{tr}(\exp(-\beta P))$. This gives the finite thermal equilibrium identity (KMS) on this factor. In the [clock convention](../../../../../../../CLOCKS.md) modular parameter $s$ corresponds to Heisenberg exposure $u=-\beta s$. The sign reflects the chosen modular orientation. The independent tests check the matrix identity on all sixteen pairs of matrix units. The [thermal calibration theorem](../../../../../../../../../../Lean/Thermodynamics/CollarTemperatureReading.lean) explains why the generator's time calibration matters.

## Two changes and a control that fails

Weight the change of the five line populations with the reference log ratio, holding the reference fixed. The contacts are settings on separate copies. The result is a first variation at the reference.

| Opening change | Sum of line odd changes | Modular response in nats |
|---|---:|---:|
| Extra work invisible to weak light | 0.00835460929 | 0.00338750256 |
| Same work, different field overlap response | 0 | 0 |

The [exposure identity](../../stress/README.md) and cancellation of word-diagonal contributions identify the first column with the material time variation at fixed dressing. On the [two measured directions](../TwoReadings.lean) the resulting reader has $w=\log(3/2), k=0$ **in the isolated contact calibration**.

Move just the lower to the negative sign. Now $A=8/15$ and the reference ratio is $5/3$. The inferred work on the equal-work comparison becomes 0.00276992. Resolving only colour versus the other two labels gives ratio one. These distinct ratios at the same frequency exclude a common nonzero KMS temperature on the enlarged set of analyzers. The [three lines of the released ring](../../balance/README.md) also test a different generator. No thermal claim about the freely evolving ring follows.

With absolute error at most $10^{-6}$ on each quarter-turn probability and exact hand settings, the balanced estimate of $\beta$ lies in $[0.4054576,0.4054727]$. The first work change lies in $[0.0083366,0.0083726]$ and the second has magnitude below 0.0000181. The changed-sign estimate on the second exceeds 0.002746. This is an input tolerance calculation with no finite-shot or timing guarantee.

## The physical clock comparison still required

The [Einstein paper's clock-and-ray argument](../../../../../../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L4106) gives a test without a radial table. Use the same proper rest ball and clocks for both changes. In $c=\hbar=1$ units let $\omega_e$ be exchange angle per proper time at contact $e$, $\ell$ the proper radius, and $d_{e,+},d_{e,-}$ opposite first-exit distances. In the flat leading approximation $d_{e,+}d_{e,-}=\ell^2-r_e^2$. Put $u_{e,\pm}=\omega_e d_{e,\pm}$ and $u_{e,R}=\omega_e\ell$. Suppose a contact's work represents local energy at that position, with the stated clock rate. The five contact changes are equal on each tested direction. Thus the [diamond kernel](../../../../../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/SmallBall.lean) would give the required mean coefficient precisely when

$$
 \frac15\sum_e \frac{u_{e,+}u_{e,-}}{u_{e,R}}
 =\frac15\sum_e u_{e,R}\left(1-r_e^2/\ell^2\right)
 =\frac{\beta}{\pi}=0.12906355241\ldots .
$$

The last equality is a prediction to test independently. The five owners must also check that the actual variation leaves the mean coefficient of the independent dressing response zero and that any additional supports are accounted for. For curved balls or a varying lapse the optical-to-proper conversion and its error must be supplied.

* A concentrated central contribution at one rate would require a radial hand flip of 0.00415857275 on the first monotone branch.
* A uniform three-dimensional density at a common rate averages the radial factor to $2/5$. It would require a radial exposure of 0.32265888103 and flip probability 0.02580216569. These are distinct spatial hypotheses.
* Even allowing arbitrary depths, nonnegative rates require mean radial exposure at least $\beta/\pi$. Treating the entire [short motion reading](../../README.md#measure-the-energy-from-motion) of 0.01 as that radial interval would give a coefficient at most $0.01\pi$. This excludes that identification only. Its $2^{32}$ field appointments do not independently measure a radial light crossing.

No proper first-exit measurement or ball assignment accompanies the five contact readings. Setting the hand speed or radius from the desired equality would reproduce it by construction. [The Lean checks](ContactClock.lean) establish the scalar inference and necessary lower bound. Identifying the physical kernel on this same region and the fixed-volume boundary cost remain open.

## Replay

From the repository root with the research environment run

~~~sh
d=model/candidate_laws/reciprocal_seam/openwave/row_26/vacuum_release/resonant/modular/calibration/clock
python -B -m model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.resonant.modular.calibration.clock.measure --verify
python -B -m pytest -p no:cacheprovider -W error -q "$d"
f="$PWD/$d/ContactClock.lean"
(cd Lean && lake env lean -j2 -DwarningAsError=true "$f")
~~~
