# Two equally fast optical clocks at one receiver

Two arrangements of a single launch excite the **same free frequency**. When the weighed source participates in one exchange, the observed rate falls for the first arrangement. It stays fixed for the second. Resetting the scale of the receiver's time labels moves both readings. The experiment separates a frequency response to the source from a common change in the receiver's clock.

[Exact line and integer calibration](line.py) · [Exterior transfer](transfer.py) · [Clock quadratures](readings.json) · [Checks against the Collider](test_clock.py)

[Extracting a common change](common/NOTE.md) from the two receivers’ recorded quadratures recovers a deliberately imposed timing error. The same test gives zero common change to reporting precision for the source alone under the two-component response model. The second optical mode has zero coupling to all 120 contacts touching the twelve pentagons.

## What a receiver can compare

Use the [four-stock high and low work preparations](../README.md#same-four-stocks-in-both-directions) on the fully enrolled Level 4 sphere, release 20261203-electric-seams-v1, seed 2026120113, manifest SHA-256 dd98ef3fee08a642666aa16e93f2113458f986dc3bd88e3c99f010314e80107a. They differ in [measured dressed exchange work](../../../../row_26/vacuum_release/resonant/README.md) by $D$ in 0.9620786664–0.9620939927. The antisymmetric word combination has the higher work. The calculation uses $D=0.9620856481722$ from the earlier two odd means. The same c2–c6 calibrations, separate minimum fields, transverse vacuum and absence of extra sector phases apply here.

1. At the transmitting aperture of face 9, circle 10 then 14 in the **same** sense. For the second test reverse the second tour. Both tours borrow the same colour at 256 through vacancies, then return it along the same path before any field comparison. Only the two loop writes remain. Nothing drives the waves after launch.
2. Measure the returning magnetic means locally at 430 and 434 in the aperture of face 429. Use a continuing commissioned record program with $N=524288$ local c3 comparisons counted on the receiver's c6 record clock. Prepare fresh copies for each reading. As in the [pulse comparison](../README.md), give the source one balanced exchange at a uniformly chosen slot in this window. The receiver does not know the slot. The horizon, exchange schedule and optical preparation are supplied.
3. Read a calibrated frequency $\theta=\arccos(2/3)$ radians per local comparison. Form early and late complex amplitudes $Z=2\sum_n w_n B_n e^{-in\theta}/\sum_n w_n$. The Gaussian weights have width $N/22$ and centres $N/4,3N/4$. The signed reading is twice the change in argument of $Z_{\rm high}\overline{Z_{\rm low}}$ between windows. It equals $N$ times the fitted angular frequency difference. Constant phase origins and positive gains in each trial cancel. The receiver needs no source timestamp or phase. Matching the two windows still requires the same local record program.

| Receiver and launch | $N$ times simulated rate change | With a changed receiver scale |
|---|---:|---:|
| 430, same sense | −0.00014939362 | −0.00025206315 |
| 434, same sense | −0.00014939361 | −0.00025206313 |
| 430, opposite senses | 0 | −0.00010266951 |
| 434, opposite senses | 0 | −0.00010266952 |

The scale control assigns the high-work readings labels $n(1+2^{-32})$ for the phase and window evaluation alone. It adds approximately $-N\theta\,2^{-32}$ to both answers. The actual same-sense fractional change is about $-3.39\times10^{-10}$ over this protocol. The measured first-order effect accumulates in phase with comparison count. A constant optical phase difference between trials would have cancelled. The frequencies are properties of extended waves read at a local port.

The receiver means are rounded to $10^{-12}$. This contributes at most $10^{-12}$ to each complex amplitude and less than $3\times10^{-9}$ radians to a reported difference since each amplitude exceeds 0.00279. The stored quadratures are rounded again at $10^{-14}$. These are simulated means. The bounds omit numerical integration, finite window bias and single-copy optical noise. Two Fourier sums from the pilot signals check the recurrence on all samples. The test also compares the first 64 steps to the separate Collider implementation.

## Why one line changes

Write $C$ for the oriented face incidence and $A$ for the diagonal face areas. Then $C^TC\,u=6A u$ exactly when the sum of the neighbouring face values vanishes at each face. [Elimination](line.py) finds 2560 pivots of the 2562-face adjacency modulo 65537. This lower-bounds its rational rank. Two recovered independent integer null vectors $u,v$ are checked on every face without reducing modulo a prime. These give the **whole** two-dimensional eigenspace. Their local values and norms are

| Wave | 10 | 14 | 430 | 434 | 0 | 289 | Squared area norm |
|---|---:|---:|---:|---:|---:|---:|---:|
| $u$ | −1 | −1 | −1 | −1 | −3 | 0 | 1920 |
| $v$ | −1 | +1 | −1 | +1 | 0 | 0 | 960 |

They are orthogonal for $A$. The free c2 relation gives $\cos\theta=1-6/18$ and $\omega=3\sin\theta=\sqrt5$. Let $U$ have the two columns divided by their area norms. The source current $k$ gives $C^Tk=4(e_{289}-e_0)$, so $a=U^TC^Tk=(12/\sqrt{1920},0)$. With the two local launch signs $x=e_{10}\pm e_{14}$, the selected line at receiver $j$ and its pilot from a full source swap are

$$
 H_j(n)=-\frac{6}{\omega}(UU^Tx)_j\sin(n\theta),\qquad
 G_j(n)=-\frac{1}{\omega}(Ua)_j\sin(n\theta).
$$

These expressions apply to one frequency component. The complete simulation retains every frequency. A [verified reflection](test_clock.py) fixes 0 and 289 and exchanges 10 and 14. Hence the two full pilot histories at the transmitting faces coincide. The opposite-sense launch has **zero** phase at the source for every possible slot. This also proves the dark control beyond weak illumination.

In the weak-light limit the [one-exposure formula](../README.md#why-a-stationary-response-follows) gives a signed response per exposure $Y_j=-(D/18)(x^T G)*G_j$ using the full pilots. The coefficient growing as $n\cos(n\theta)$ is determined by the selected line alone. Different-frequency sine convolutions are bounded geometric sums. The equal-frequency term uses

$$
 \sum_{m=0}^n \sin(m\theta)\sin((n-m)\theta)
 =\tfrac12[\cot\theta\sin(n\theta)-n\cos(n\theta)].
$$

Dividing its growing coefficient by the signed free sine amplitude gives the high-minus-low angular rate derivative

$$
 \Delta\theta_{\rm same}'=-\frac{D\,\|a\|^2}{36\cdot6\cdot\omega}
 =-\frac{D}{2880\sqrt5},\qquad
 \Delta\theta_{\rm opposite}'=0 .
$$

Equivalently, the c5 vacuum-to-vacuum overlap of a swap is $D$. Its block on the two one-photon modes is $D(I-dd^T)$ for $d=a/\sqrt{36\cdot6\cdot\omega}$, obtained by moving the one creation and annihilation operator past the real displacement. The vacuum subtraction gives the same rank-one change. The transfer calculation avoids assuming isolation of the one-photon block in an interacting spectrum.

The measured dark-work interval predicts the nonzero derivative between −0.00014939636 and −0.00014939397. Both exterior pilot histories at finite $N$ give −0.00014939506 in linear light. The simulation uses the actual sine response of a unit pair, giving the small difference visible in the table. This identifies a first-order line shift. It does not assert a persistent eigenfrequency at fixed nonzero exchange as time tends to infinity.

## If every contact is released

For exchange exposure $\epsilon$ before every c2 update, use the signed linear meter

$$
 \frac{2}{N}\,\Delta_{\rm late-early}
 \operatorname{Im}\frac{Z_{\rm high}-Z_{\rm low}}{\epsilon Z_{\rm parked}}.
$$

It equals the first-order rate derivative in the limit of weak exposure with the window held fixed. Only one charge-writing exchange connects the initial alternatives, so its numerator derivative is obtained from the same sum over slots, without the random-slot factor $1/N$. For unit illumination it gives −0.00014939361 and zero. The [full release bound](../all_contacts/README.md#finite-error-on-the-full-contact-program) applies to the paired launch as well. The input loops are fixed common displacements with no further tour after release. The terminal error per exposure is at most $3024N^2\epsilon$. Each weighted amplitude costs at most twice that, so at $\epsilon=2^{-65}$ the meter error is below $8\cdot3024N\epsilon/0.00279<1.24\times10^{-7}$. The gap interval contributes below $1.4\times10^{-9}$. This bound is conditional on the finite calibration and computed blank and pilot readings. At such small exposure the direct magnetic difference is below the original mean bins. The derivative and bound supply the comparison.

**Scope for OW-27.** The source predicts a rate change of one freely returning line and an [inward turn of a pulse](../README.md) on this chart. The equally fast orthogonal line at each receiver excludes a common receiver-clock change as the entire cause. The exchange couples selectively to one pattern. The [active material control](material/README.md) times two hands between the identified arrivals of two pulses. Their rates remain fixed even when three source exchanges change the field at the receiver. A gravitational interpretation would need the same independently inferred geometry to predict that comparison and the bending. Neither the pattern-selective shift nor its control excludes an additional common contribution.

## Replay

From RER with the sibling Collider checkout run

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_27.phase_source.stationary.clock
python -B -m "$m.line"
python -B -m "$m.transfer" --verify
python -B -m pytest -q -p no:cacheprovider model/candidate_laws/reciprocal_seam/openwave/row_27/phase_source/stationary/clock/test_clock.py
~~~
