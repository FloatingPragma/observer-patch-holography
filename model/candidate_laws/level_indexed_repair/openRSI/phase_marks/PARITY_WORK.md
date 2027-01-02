# Can 10 test which part of a flip belongs to the weighed source?

**2a and 2b · OW-26/27 calibration · bounded Level 202, opening 1486.** At 10 a fixed question about a payment has five changes toward odd and three toward even. The proposed microscopic description predicts a **four-to-one ratio** between two energy comparisons at 10. This ratio follows for every unitary evolution meeting the phase, sampling and endpoint assumptions below. A definite counter left unchanged by either phase treatment gives zero for both contrasts, so its ratio is undefined. The same analysis gives a way to predict a minimum initial inward acceleration at 19 from a clock at 40, even if the drive at 10 changes arbitrarily fast.

The [replay](parity_work.py) checks all 144 histories funded at 10. Across the eight observers they contain **two distinct collections of signed records**, each repeated 72 times. Observer 40 has only one distinct record. Both collections give the same directions. The phase and energy instruments are proposals. The timing, energy coverage and spherical tests below remain open on the law. No independent control of the repair process is inferred from a signed entry.

## Keep the same eight intervals

Take the [104 contrast after first clearance](RESETS.md#from-signed-records-to-the-one-bit-test), both priorities separately. Count entries at 10 from one, including issues and receipts. In each interval ask whether the balance is odd after the completed payments at entries $k-3$ and k. The two payments are triples with no receipt between them. Seven exchanges via 23 fit between receipts 1, 4, 7, 10, 13, 16, 19 and 22 at 40.

| Later entry k at 10 | 21 | 48 | 75 | 98 | 117 | 125 | 148 | 175 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Earlier balance | 92 | 77 | 62 | 49 | 38 | 34 | 21 | 6 |
| Later balance | 89 | 74 | 59 | 46 | 35 | 31 | 18 | 3 |
| Change of odd bit | +1 | −1 | +1 | −1 | +1 | +1 | −1 | +1 |

**Microscopic hypothesis.** A fixed binary projective detector on identically prepared copies resolves these endpoints with error at most $\epsilon<1/2$ per reading. It has no access to an answer key, clock label or changing choice of basis. Allow fresh preparations between intervals. Within each, include the apparatus, memory, controls and environment in an absolutely continuous unitary evolution with instantaneous generator H. Integrals below must exist. Arbitrary changes of H are allowed. An instantaneous unaccounted change of the preparation would break the test.

Use the clock at 10 extended to the participating apparatus. Require the same preparation, stopping rule, energy reference and instantaneous operators in every arm up to the intervention. At a random stop, compare the mean energy after a short phase operation with a sham on separate copies, keeping the generator fixed during the comparison. Bound any disturbance due to switching, stopping, timing and unobserved channels. The reading is an energy difference of the specified system. A bill for running the phase controls includes other costs.

Select the stop uniformly in measured duration over the **union** of the eight intervals. One implementation draws a uniform time in an independently registered enclosing interval and assigns zero contribution outside the eight windows. Use the same denominator in every arm. The dates at 10 must be reproducible or measured in a way that leaves the sampled history intact. Equal probability for each k generally gives different weights. No conversion from repair order to elapsed time is assumed.

## A second comparison with no adjustable scale

First put the phase on the destination of each flip. Write P for the corresponding projector within that interval, odd in five and even in three. Compare $V_\phi=\exp(-i\phi P)$ at $\phi=+\pi/2,-\pi/2$ to the sham. Define $m_{X,+}$ and $m_{X,-}$ as the two mean changes for energy X, each treatment minus sham. Use

$$
 J_X=m_{X,-}-m_{X,+},\qquad S_X=m_{X,-}+m_{X,+}.
$$

For now read the complete generator $X=H$. Reserve a new set of copies with the phase **always on odd**, even when the destination is even. Call its contrast $J_H^{\rm odd}$. For certain endpoints the prediction is

$$
 J_H>0,\qquad \boxed{J_H^{\rm odd}=J_H/4}.
$$

The first four intervals together contribute zero to the second contrast. A zero in both tests fails the positive control. A separate half turn should return a mean change of $S_H$.

To prove this and price the covered part, put $p=\langle P\rangle$. For any measured Hermitian energy X define

$$
 W_X=2(\langle PXP\rangle-\Re\langle XP\rangle),\qquad
 B_X=-2\Im\langle XP\rangle.
$$

Here $W_X$ is exactly the change after an ideal projective measurement with its answer ignored, since the two blocks are $P$ and $I-P$. Expanding $V_\phi=I+(e^{-i\phi}-1)P$ gives

$$
 \langle V_\phi^\dagger X V_\phi-X\rangle
  =(1-\cos\phi) W_X-\sin\phi\,B_X .
$$

This identity holds for mixed preparations too. Integrate $W_X,B_X$ in $dt/\hbar$ over the union to obtain $w_X,d_X$. The common meter gain and sampling normalization give $S_X=2c w_X$, $J_X=2c d_X$ for one positive c. The evolution equation gives $B_H=\hbar\,dp/dt$. Hence $d_H$ is the sum of changes in destination probability, at least $8(1-2\epsilon)$. Reversing the projector changes the sign of B alone. The odd test therefore sums five positive and three negative terms of magnitude in $[1-2\epsilon,1]$. In particular

$$
 \frac{2-10\epsilon}{8-10\epsilon}
 \le\frac{J_H^{\rm odd}}{J_H}
 \le\frac{2+6\epsilon}{8-6\epsilon}.
$$

The ratio increases with the sum of the five magnitudes and decreases with the sum of the other three. At error $10^{-4}$ the interval lies inside $(0.2499,0.2501)$. These tolerances address endpoint errors. Add phase, sampling and meter uncertainties separately. Compare a joint confidence region for the contrasts with these inequalities, keeping the denominator bounded away from zero.

This protocol intervenes on fresh copies. The earlier signed record, including any copy another observer has already received, stays in the history.

## A lower bound using only the part that gravitates

Independently identify a positive energy A of the enclosed source, with a fixed physical subtraction. Measure its changes on matched copies in the same units as H. A need not generate the entire response. Assume a common positive gain after relative calibration. Define the actual integrated excitation $\mathcal A=\int\langle A\rangle dt/\hbar$ on the unperturbed intervals.

Since A remains positive on every phase-rotated preparation,

$$
 0\le\mathcal A+(1-\cos\phi)w_A-\sin\phi\,d_A .
$$

Maximizing the implied lower bound over one common angle yields the observer test

$$
 \boxed{\mathcal A\ge\sqrt{w_A^2+d_A^2}-w_A
 = d_H\,\frac{\sqrt{S_A^2+J_A^2}-S_A}{J_H}.}
$$

The fraction cancels both gain and total sampling duration. Only measurements of differences entered. The physical lower reference and the identification of A with energy inside the weighed system still matter for the implication to gravity. The unperturbed source alone has to meet the mass inequality. The probes on the other copies need no such coverage.

* **One meter.** If $[H-A,P]=0$ throughout each interval then $B_A=B_H$ and $W_A=W_H$. In this case a single comparison suffices. If reading and ignoring parity adds no energy on average, $w_H\le0$, then $\mathcal A\ge8(1-2\epsilon)$. The sign test alone requires no calibrated quarter turn. A commuting remote term can change any number of times.
* **Two meters.** Allow a remote drive to contribute. For example, verify $2J_A\ge J_H>0$ and $4S_A\le3J_A$ after all errors. Then $\mathcal A\ge d_H/4$. In fact $\sqrt{S_A^2+J_A^2}-S_A\ge(4J_A-2S_A)/5\ge J_A/2$. A sufficient test for the second inequality in the measurement prescription is $7m_{A,+}+m_{A,-}\le0$. The signed response ratio $J_A/J_H$ can lie outside $[0,1]$ when terms cancel.
* **Failure control.** A positive A acting on a spectator can commute with parity while every flip is driven from outside. Both A contrasts then vanish. The four-to-one prediction for H still holds. Conversely if A contains a fraction f of H plus a commuting term, both its contrasts scale by f. Comparing the same changes at A and H can distinguish these cases.

## A clock comparison that does not need a service period

There is another way to sample. Take uniform stops **within each individual interval** on the clock at 10. Use that interval's own mean changes and normalize by its own positive $J_{H,i}$. The same proof gives

$$
 \mathcal A\ge(1-2\epsilon)\sum_{i=1}^8
 \frac{\sqrt{S_{A,i}^2+J_{A,i}^2}-S_{A,i}}{J_{H,i}} .
$$

Each summand cancels its own duration and gain. This version needs neither the relative lengths of the eight intervals nor a common gain between them. The two meter channels still require the same gain within each interval. Pooling eight unnormalized means with equal weights would generally spoil the previous union test. The [equal interval lottery](SAMPLING.md) proves a separate pooled sign test under a common energy ceiling. It also treats bounded bias in the stopping density.

**Reserve a duration ratio at 10.** With a stable meter gain b across intervals and no rejected stops, $J_{H,i}=2b\hbar\,\Delta p_i/\tau_i$ for local duration $\tau_i$. Thus for any two of the eight intervals,

$$
 (1-2\epsilon)\frac{J_{H,j}}{J_{H,i}}
 \le \frac{\tau_i}{\tau_j}
 \le\frac{J_{H,j}}{(1-2\epsilon)J_{H,i}} .
$$

For example, a contrast twice as large at entry 21 as at entry 48 predicts half the duration for certain endpoints. Compare with a second local timer withheld from the energy fit. Sampling uniformly still needs a validated local time standard or an equivalent random sampling procedure. A service with three issues need not take the same duration as another. No extra absolute scale follows from this ratio.

## Keep the release at 19 out of the fit

Use light-speed units and $\ell^2=G\hbar$. Keep [the source and optical hypotheses](FALL.md#the-physical-premises) with the microscopic drive replaced by the comparison above. Match elapsed times and conjugate energies from 10 to the stationary extension of 40's clock. Require the action integral to be invariant under this conversion. A constant lapse rescales duration and energy reciprocally. The order of payments alone cannot establish this relation.

In particular assume regular static spherical Einstein balance with the density and radial pressure signs, the same exterior vacuum band, causal crossings, negligible disturbances and [coverage by the same redshifted mass](../../experiments/tidal_shape/registration/sky/MASS.md#what-the-gravity-implication-needs). Write $Z$ for the exterior mass length divided by the lapse of 40 in the exterior convention, D for the radial crossing time in 40's units, and $\tau$ for the combined duration of the eight intervals in those units. It suffices to have the integrated coverage $G\hbar\mathcal A\le Z\tau$. Account for all interactions crossing the boundary when identifying A. A positive arbitrary operator on the local memory has no automatic claim to this coverage.

Observer 19 sends a weak outward pilot to 40. Require the arrival to launch sine ratio at most $1/2$ and reception to emission pulse spacing ratio at least one. For tangential launch $D/Z>C=2.411$. For launch sine at least 0.9999 use $C=2.13$. In either case [the release inequality](FALL.md#predict-the-release-without-using-it-in-the-fit) gives $gD^2/Z\ge2/3$ for an inward acceleration g measured locally by short ranging to a probe released from rest at 19.

The duration T between receipts 1 and 22 at 40 includes fourteen crossings disjoint from the eight flip interiors. Thus

$$
 T\ge14D+\mathcal A\ell^2/Z,\qquad
 T^2>56C\mathcal A\ell^2,\qquad
 gT^3\ge882\mathcal A\ell^2 .
$$

The time bound uses the arithmetic and geometric means. For the release maximize $D^2(T-14D)$ at $D=T/21$.

| Tests passed | $\mathcal A$ at least | $T/\ell$ greater than | $gT^3/\ell^2$ at least |
|---|---:|---:|---:|
| Commuting remainder, unread change nonpositive, certain bits, tangent | 8 | 32.8 | 7056 |
| $J_A=J_H>0$, $4S_A\le3J_A$, error $10^{-4}$, near tangent | 3.9992 | 21.8 | 3527 |
| $2J_A\ge J_H>0$, $4S_A\le3J_A$, error $10^{-4}$, near tangent | 1.9996 | 15.4 | 1763 |

Keep G and $\hbar$ independently calibrated. Use an upper error bar for T in converting to an acceleration floor. This concerns the full source under one preparation. No subtraction of two lower bounds gives a grant's incremental attraction.

## Why the work comparison matters

**Cheap switches fail this test.** In the [rapid switching control](RESETS.md#sharp-action-for-a-bounded-number-of-switches), let $r\ge2$ and $\delta=\pi/(2r)$. A half turn of spectral phase $\pi$ about the ground ray at angle $a_j=(j+1/2)\delta$ takes the real input at angle $j\delta$ to the next one. Price the full noncommuting part. Its excitation action for an exact flip is $r\pi\sin^2(\delta/2)<2/r$. During a step the real part of the coherence in the energy basis averages to zero. The mean population of the odd detector is

$$
 (1-e)\sin^2 a_j+e\cos^2 a_j,\qquad e=\sin^2(\delta/2).
$$

After ignoring a parity measurement, the mean extra excitation in gap units is $\cos\delta\,\sin^2(2a_j)/2$. The squared sines sum to $r/2$ by the finite geometric series. Thus $w_H=r\pi\cos\delta/4>r/2$. The very operation that makes the excitation small makes the unread comparison expensive. Testing only the two exact endpoints would give zero unread change whatever the drive. This is consistent with the [obstruction for time-dependent generators](https://arxiv.org/abs/2303.09423).

**Sharpness of the microscopic inequality.** For one flip let P select the second component. Choose $0<\phi<\pi$ and any frequency $\omega>0$. With a normalized two-level vector $\psi$ and $p=|\psi_1|^2$, prescribe

$$
 H=A=\hbar\omega(I-|V_\phi\psi\rangle\langle V_\phi\psi|).
$$

This can be a precomputed drive. Solve $\dot p=2\omega p(1-p)\sin\phi$ from $\epsilon$ to $1-\epsilon$, for $0<\epsilon<1/2$. The two component phase rates are $-\omega p(1-\cos\phi)$ and $-\omega(1-p)(1-\cos\phi)$ respectively. Substitution gives the Schrödinger equation and

$$
 \langle H\rangle/\hbar=\dot p\tan(\phi/2),\qquad
 W_H/\hbar=\dot p\cot\phi .
$$

Thus $w_H/d_H=\cot\phi$ covers every real ratio, and the bound is attained since the rotated vector has zero energy. For exact endpoints use short real rotations to and from the interior path. A constant generator $\hbar\omega(I+\sigma_y)$ advances the real angle at rate $\omega$ with zero unread change. The extra action tends to zero with the angle. Choose the interior cotangent to keep total $w_H$ fixed. This gives an infimum for the exact endpoint test. No joint saturation of the propagation or gravitational bounds is asserted.

Run `python3 -IBS parity_work.py` here. It checks the eight windows and both priorities, exact rational samples of the sharp construction, the gain and coverage comparisons, the optical arithmetic and the ratio tolerances. The rapid switch check is a numerical cross-check of the analytic calculation. It supplies no missing meter readings.
