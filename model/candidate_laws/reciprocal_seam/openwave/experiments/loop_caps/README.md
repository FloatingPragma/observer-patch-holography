# Can observers predict motion from the part of a source they share?

**Yes, for a passing electric disturbance.** Two charged circuits put the same energy on every seam in either sign arrangement. Observers 260 and 304 can later tell how often the circuits ran in the same direction. Their reading predicts which way a released marker's motion changes, including a reversal two records later. A mobile neutral marker shows no change. A separately marked light signal keeps its travel record.

The same switch tests a premise of ordinary OPH gravity. The change in modular charge **grows** as the receiving region expands. Even allowing arbitrary signed masses, radial moments and radius assignments, a two-moment law cannot explain the three tested columns together. This narrows where to look for the physical ball comparison in [the Einstein paper](../../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.pdf). The result applies to this cap algebra, preparation and precision.

[Measured inputs and predictions](readings.json) · [All-path check](histogram.json) · [Rank proof](CapRank.lean) · [Receiver proof](Receiver.lean) · [Source to an exterior](../static_exterior/README.md)

## Prepare and weigh the circuits

Use the complete fully enrolled Level 4 sphere from release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `dd98ef3fee08a642666aa16e93f2113458f986dc3bd88e3c99f010314e80107a`. The archive supplies the wiring. All experiments below are commissioned model calculations. The [law](../../../SPEC.md) supplies c2 through c6, including the clock convention, action unit $\kappa=18$ and c5 Gaussian vacuum. A field comparison is one record in the continuing observation program. A marker's separate exchange exposure is calibrated on an isolated exchange hand. Neither reading by itself supplies proper time.

* On fresh copies of an upper-single background, owner 3343 sends a lower single carrying $-3$ thirds along the recorded route. The three balancing colours stay parked. Tour one rim, bring the lower back by the reversed approach and repeat on the other rim. The booked full exchanges restore every stock. The two approach paths of 91 and 89 links cancel electrically. There is no free field advance during these bookings. [Complete itineraries](histogram.json)
* Write $C$ for oriented seam-by-face incidence. A circuit around face $i$ gives $3Ce_i$ or its negative. Faces 1 and 289 share no seam or owner. The two signed programs leave $E_{\rm add}=3\sigma C(e_1+s e_{289})$ with $s=\pm1$. Keep the sign label and average the two global directions $\sigma=\pm1$ equally in each arm. This removes every cross term with a fixed background. Face 0, the pole, supplies a shorter five-seam control.
* Before the first free step, the added flux on faces is zero. After subtracting the blank the conserved energy in action units is $\|E_{\rm add}\|^2/(2\kappa)$. One polar loop costs $5/4$, one ordinary loop $3/2$ and the pair $3$. Changing $s$ leaves even the per-seam averaged squares fixed. A meter comparing two different seams can already tell the difference. Both circuits enter the circulation around faces 0 and 425. A curl-squared assignment need not agree.

## Follow the same sign correlation

At observer 260 the outgoing seam toward 304 separates faces 11 and 156. Each endpoint can verify the other by reversing its sign. At record four the two separate wave signals on this seam are $-2/2187$ and $-1/2187$. At the first three records at least one is zero. The fourth squared reading therefore changes by exactly $8/4782969$ between relative signs. A third circulation around face 9 gives a marked waveform. On subtracting the unmarked return, all 21 signed samples agree across the two sources. The [same argument](Receiver.lean) applies to any linear transfer on a fixed chart and schedule. It does not cover a change of chart, nonlinear feedback or another clock.

Let $p$ be the probability of like orientation. At record eight the two signals $x,y$ are approximately $-0.03314,-0.06171$. Record eight was chosen after inspecting signal size. In each pair take half the difference between independent replicas with global direction reversed, keeping the same relative sign. Let $V$ denote the noise variance of that half difference. Its second moment $R$ gives

$$
 p-\tfrac12=\frac{R-(V+x^2+y^2)}{4xy}.
$$

Thus **one receiver suffices** for any observable averaged over these preparations. Multiply its calibrated same-minus-opposite contrast by this factor to predict its change from independent orientations. A receiver where $xy=0$ cannot do this.

On $2^{32}$ simulated pairs the [receiver](receiver.py) uses only the mean square 3.949985998 and its calibration. The inferred interval is **0.702 to 0.782**, containing the generator setting 0.75. This is a held mixture within the specified family, with both pure arms known. The simulated sufficient statistics are a binomial count and one noncentral chi-square draw, implemented by a normal and a central chi-square. The estimator never reads the sign count. The precision requires many copies.

For $N$ pairs, $t=\ln600$ and $B=\max (x\pm y)^2$, the squared-noise and linear Gaussian terms have total error at most $2V(\sqrt{t/N}+t/N)+2\sqrt{2VBt/N}$ outside probability $4e^{-t}$. Add $\sqrt{t/(2N)}$ to the fraction error for the random sign count. The union bound gives 99% coverage under the stated independent Gaussian model. The separate $10^{-11}$ allowance in the measured square covers counter rounding and the vacuum covariance interval. This does not bound generator bias, laboratory noise or machine error in the sampler. The raw seam variance follows from the potential-centred covariances below as $\kappa d^T(X+P/36)d$ for $d=e_{11}-e_{156}$ on two unit-area faces. Divide by two for $V$.

## Forecast the released marker

After $n$ records park the field. Introduce the same [six-site dressed packet](../../row_26/vacuum_release/cone/README.md) on each copy, with common real preparation phases and the additional distant balancing stocks of that test. The tag is exchanged freely during the booked material exposure. For a path through corner $j$ of face $f$, let $d_j=2e_f-e_{b_j}-e_{b_{j+1}}$ where the $b$'s are consecutive neighbouring faces. On each separate source pulse write $E_k=Cq_k$ after subtracting the reference. Only seam differences enter

$$
 \theta_{ji}=-\frac{Q}{3\kappa}\sum_{k=0}^{n-1}d_j^T q_{k,i}.
$$

Indeed $\Phi_n=-C^TC\sum_{k<n} q_k/3$. The radiative part of a path translation is the minimum-norm solution with difference $Qd_j$, giving the phase $Qd_j^T(C^TC)^+\Phi_n/\kappa$ by the canonical bracket. A common sign convention cancels. The real c5 visibility $F_j$ comes independently from the [twelve switch readings](../../row_26/vacuum_release/clock_gradient/README.md). A coherent displacement multiplies the overlap by a phase, and global reversal averages the phase factor to a cosine. For radial corner weight $v_j$ equal to the inward offset divided by twelve, the two-path release identity now gives

$$
 a_+-a_-=-2\sum_j v_j F_j\sin\theta_{j1}\sin\theta_{j,289}.
$$

The [electric reader](release.py) predicts the first nonzero lower-tag contrast at records 5, 7 and 9 on faces 9, 43 and 21 respectively. The [independent histogram](histogram_check.py) uses the final magnetic flux, solves on the complete chart and sums all 2,292 owner and electric path terms through order seven. It also evaluates the initial coefficient independently. The changes below are **relative to independent orientations**, in millionths of a face spacing per squared exchange exposure, rounded outwards for intervals.

| Release record at face 9 | Tag in thirds | From the eighth reading | Held initial coefficient |
|---|---:|---:|---:|
| 10 | −3 | +118 to +165 | +146.09 |
| 12 | −3 | −121 to −86 | −107.08 |
| 10 | +1 | +13 to +20 | +17.25 |
| 12 | +1 | −15 to −10 | −12.64 |
| Both | 0 | 0 | 0 |

One sign of the circuit by itself can produce a large drift. Reversal cancels this drift in the initial current. At exposure $1/32$ the **full same-minus-opposite** inward shifts for the lower are $+2.8530\,10^{-7}$ and $-2.0911\,10^{-7}$ face spacings. The path truncation allowance is $4.81\,10^{-14}$ per arm. These are simulated means, with no claim of a single-copy displacement measurement. The switch forecasts use the counter bounds of the twelve-hand study, separate from the sampling interval and floating-point evaluation.

## Three tests of the mass interpretation

The pole rim pools three nested sets of faces, through two, three and four face contacts from 0. Every set contains the same circuits. It compares the expectation of its ordinary modular generator after a write with its expectation before it, in nats. Each number is the mean of the two labelled directions. For a coherent displacement this is also its relative entropy against the reference. Relative entropy of the unlabelled mixture is different. For a first-law reading, mix a small fraction of the labelled write into the reference and use the modular expectation slope. No entropy change of a single unitary displacement is asserted.

| Faces | Polar circuit | Circuit 1 | Pair, like minus unlike |
|---:|---:|---:|---:|
| 16 | 7.93019 | 7.91104 | 0.16758 |
| 31 | 11.33354 | 12.41311 | 0.52405 |
| 51 | 14.70981 | 16.70676 | 0.72922 |

The last contrast has a certified half-width below 0.00254. Use the [intervals](readings.json) for inference.

1. The [ball kernel](../modular_monopole/README.md) gives $s_R=\pi(RM-I/R)$ for compact support, where $I$ is the second radial moment. Equal integrated energies would give a contrast proportional to $1/R$. The observed positive contrast increases by more than 0.356 between the first two groups. At errors below 0.178 per contrast, **any** increasing radii in that formula imply a positive extra mass contrast. This tests the electric energy assignment even if the radial distribution is unknown.
2. Allow even a new signed mass and second moment per column. For arbitrary weights the matrix $S_{ij}=A_iM_j+B_iI_j$ has rank at most two. The measured matrix passes the opposite test. The [rational checker](measure.py) verifies $\|1-DS\|_\infty+3\delta\|D\|_\infty<0.89$ at the interval centres with $\delta$ the largest half-width **plus 0.006 per entry**. Here $D$ is the proposed left inverse and the norm is maximum absolute row sum. [Lean](CapRank.lean) proves the contradiction and the two-radius mass bound. Thus the positive contrast by itself cannot be promoted to a compact extra mass on all three regions.
3. A mobile neutral body with independently calibrated recoil also tests a universal force. Here a mobile neutral tag has zero initial response to the switch. The charged response reverses and the added light mark propagates unchanged. The source radiates once released. These records do not establish a stationary enclosed stress, a proper-volume survey, a gravitational delay or a common acceleration. The rank test allows corrections larger than its bound, an extended source, other regional algebras or a different relation between the observed caps and bulk balls.

[How the pulse records give the intervals](#reconstruct-the-modular-generator) · [Bending and delay from the chart alone](../../row_27/pentagon_light/optics/README.md)

## Reconstruct the modular generator

**Inputs.** The [pulse reader](pulses.py) uses the same chart and the [gap certificate](../../row_27/pentagon_light/local_response/gap.py). It repeats a loop launch at each of the 51 faces and divides the change by three. The returning seam records give potential differences by path sums, with face 0 as reference. Only faces through the fifth ring are read. This outer collar supplies one neighbour layer for the Laplacian. The receiver sums deterministic simulated means. The very fine arithmetic here does not imply experimental resolution on single copies.

**Pulse filter.** Put $L=C^TC$, $A_{ff}=\deg(f)/6$, $M=A^{-1/2}LA^{-1/2}$. Each unit launch has $q_{-1}=q_0=e_f$ and $q_{n+1}=2q_n-q_{n-1}-A^{-1}Lq_n/9$. With $\cos\theta=1-\lambda/18$ on an eigenmode of $M$, consecutive records at $2j-1,2j$ average to the response $\cos(2j\theta)$. Set $t=15/16$, $\gamma=4t/(1+t)^2=960/961$, $z=2\cos^2\theta/\gamma-1$. On $0.01<\lambda\le9$ we have $|z|\le1$. The Legendre generating function gives
$$
 \frac{1}{\sqrt{\lambda(1-\lambda/36)}} =
 \frac{1+t}{3}\sum_{n\ge0} t^n P_n(z).
$$
The truncation at 950 has error bounded by $(1+t)t^{951}/[3(1-t)]$. Expand in $\cos(2j\theta)$ using $tz=(1+961\cos(2\theta))/1024$. Scaling each polynomial by $4096^n$ gives an integer recurrence with checked exact divisions. The retained weights are rounded to $10^{-31}$ and have absolute sum below 65. This requires records through 1,900. The constant mode need not have the target value since both readers annihilate it.

Write $H$ for the resulting return operator in face coordinates, modulo a constant per column. For the [potential-centred algebra](../../row_28/cap_modular_clock/README.md), $q-\Phi/(6A)$ and $\Phi$ have zero symmetrized cross covariance. With both divided by $\sqrt\kappa$, their c5 covariances are
$$
 X=\tfrac12(I-A^{-1}L/36)H A^{-1},\qquad P=\tfrac12 L H .
$$
This follows by diagonalizing the conserved oscillator in these variables. The coordinate and momentum variances in area units are $1/(2\omega')$ and $\omega'/2$, where $\omega'=\sqrt{\lambda/(1-\lambda/36)}$. Use differences on both sides of $X$ and symmetrize the readings. The [Collider reduction](https://github.com/muellerberndt/large-defect-collider/blob/1a06d08/science/sphere_vacuum/caps.py) gives a separate mode construction.

**Arithmetic enclosure.** Two base-$10^{17}$ limbs per entry implement directed rounding to $10^{-34}$ per update. In the high limb the largest numerator is at most $72\cdot10^{17}$ and in the low limb at most $53\cdot10^{17}$. The impulse of a recurrence error after $m$ further steps has operator norm at most $m+1$ in the area norm by the sine multiple-angle bound, including its zero-mode limit. Conversion from the full area 2560 to one face costs at most $\sqrt{2560/(5/6)}<56$. Hence each history entry has rounding error at most $56 n(n+1)10^{-34}/2$. For differences use twice this amount times the filter norm. A factor four on truncation and coefficient error covers the two endpoints and area conversion. The bound on a filtered difference is $1.4\,10^{-24}$. The absolute row sums of $L$ are at most 12, and $\|A^{-1}\|_\infty\le6/5$. A conservative factor 50 covers both formulas and reference subtractions. A final rounding on a $10^{-25}$ grid leaves less than $10^{-21}$ per entry.

**Regional charge.** Let $J$ take differences against the first face. In the cap condition on the central sum of fluxes. The conjugate variables are the fluxes except the first, with conditional precision $JP^{-1}J^T$ using the raw cap block $P$. This follows by substituting the first flux as the total less the others. The pulse changes no initial mean flux or central distribution. The [quadratic reader](charge.py) uses
$$
 K_q=\int_0^1 \left[JXJ^T-u^2JP^{-1}J^T/4\right]^{-1}\,du .
$$
Whiten the position covariance and diagonalize the second form. An eigenvalue $\lambda'=1/(4\nu^2)$ gives $\operatorname{atanh}(\sqrt{\lambda'})/\sqrt{\lambda'}=\nu\log[(\nu+1/2)/(\nu-1/2)]$ for symplectic eigenvalue $\nu$. This is the displacement coefficient of the thermal oscillator in whitened coordinates. A signed circuit list $b$ therefore contributes $(Jb)^TK_q(Jb)/4$, including $3^2/(2\kappa)$. The individual labels are averaged after this calculation.

**Bounds on nearly pure modes.** High precision proposes a diagonalizing matrix in the zero-sum subspace. Integer residuals verify the proposal. For an approximate flux inverse $Z$, bound $e=\|PZ-1\|_\infty$ including entry errors. Then $\|P^{-1}-Z\|_\infty\le \|Z\|_\infty e/(1-e)$. In the proposed basis the position residual from identity and precision residual from the diagonal have combined symmetric operator norm bounded by their absolute row sums, including the propagated covariance errors. Divide by the smallest $1-\lambda'$ to obtain a relative error $r<1$ valid on the whole integral. Inversion brackets each positive quadratic reading by factors $1/(1+r)$ and $1/(1-r)$. The scalar integral uses rational half-angle bounds until its squared argument is at most $1/2$, then sums 128 positive terms with outward rounding and geometric tail. The saved intervals include these errors. They depend on the stated model and preparation.

## Replay

From the research repository with the pinned Python dependencies and sibling Collider checkout, run

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
m=model.candidate_laws.reciprocal_seam.openwave.experiments.loop_caps
d=model/candidate_laws/reciprocal_seam/openwave/experiments/loop_caps
python -B -m "$m.measure" --verify
python -B -m "$m.histogram_check" --verify
python -B -m pytest -q "$d"
base="$PWD/$d"
(cd Lean && for f in CapRank Receiver; do lake env lean -DwarningAsError=true "$base/$f.lean" || exit 1; done)
~~~
