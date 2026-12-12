# Can the same charge move freely around all six links?

**The lowest charged line has a circulation inertia between 1.20270 and 1.20357 in the specified loop units.** Moving one backing stock gives 1.20070 to 1.20156. The neutral partner gives unity within the count resolution. All three source labels have nonzero weight on the same lowest charged line. This measures a response of the whole circuit. It does not give a free electron mass.

[Preparation and counter simulation](loop_scale.py) · [Independent response sum and oscillator checks](test_loop_scale.py) · [Three disjoint deliveries](REGISTERED_INERTIA.md) · [Continuous field convention](RELEASE.md)

## Turn on every crossing

Use [the signed aperture](LABEL_CLOCK.md) on footprint 79044096602096 of `20261203-electric-seams-v1/level202-r7904`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. In circuit order the six owner offsets are 1365534112, 1365534480, 1365534656, 1365534560, 1365534032 and 1365534160. Keep seats 6 through 9 outside the circuit fixed at offsets 1365534115, 1365534113, 1365534482 and 1365534483. They hold three colour stocks and the neutral upper in that order. On separate copies exchange the last two including the electric write, or exchange the mobile and parked weak roles before preparing the fields. Each placement uses its own minimum longitudinal field consistent with all ten signed charges. The code checks every divergence and every crossing, including 5 to 0. A full turn writes a circulation.

On replicas open all six vacancy exchanges simultaneously with the two field modes of faces 4096602096 and 4096602337. Use the [continuous exposure](RELEASE.md#source-and-clock) at the principal c4 rates $\nu=\theta/h$ with $h=1/3$, c5 covariance, no added linear phase and no activation cost. The closure is a supplied instrument. Owner 1365534112 compares both arms after 6000 neutral hand exposures with matching readings at the other contacts. This is a declared calibration, separate from the archive's sequence of repairs.

Let $T$ move one pitch clockwise, displacing both modes by the measured transverse projection of the link write. For the lower $z_{sk}=3R_{sk}/\sqrt{2\kappa\Omega_k}$ in the [release convention](RELEASE.md#coupling-from-the-seam-readings). For the upper $z=0$. The observer sets a phase $x$ on each clockwise crossing and its inverse on reversal. Write $V_i$ for the squared longitudinal field in electric thirds divided by 36. On the full mode space use
$$
H(x)=\sum_k\nu_k N_k+V+J-\tfrac J2(e^{ix}T+e^{-ix}T^\dagger).
$$
Here $J=1$, with a changed law halving the charged exchange at every crossing. A rephasing moves the whole twist $6x$ onto the closing bond. A phase with zero circulation can be removed entirely. This is a loop measurement.

Let $E(x)$ be the lowest energy. Its derivative is the signed circuit current by differentiation of the eigenvalue equation. Conjugation reverses $x$, so at zero the simple ground line has zero current. Define the inverse circulation inertia as $E''(0)$. Its reciprocal has units of action times neutral exposure per squared pitch. The neutral uniform line has $E(x)-E(0)=1-\cos x$ near zero. No pitch-to-distance calibration or conserved external momentum is assumed.

## A split clock at four settings

Supply the same normalized zero-twist trial vector $f$ at every setting. This is the lowest vector in the sector of at most seven total mode quanta. Its amplitudes are designed using the instrument. No twisted vector is supplied. Split the control, apply $H(0)$ and $H(x)$ respectively, recombine, and read either sign quadrature. Keep all final positions and all field outcomes. The complex return is
$$
z(x)=\langle e^{-itH(0)}f,e^{-itH(x)}f\rangle,\qquad t=6000.
$$
A common rest energy cancels. At $x=0.005,0.010,0.015,0.020$ use $2^{42}$ simulated trials per quadrature. The nominal counters use the full projected evolution, including every excited line in the projection. Seeds are 79044096602101 through 79044096602104. The interval below allows for the omitted field occupations as well as excitation of other lines. There are only two modes throughout.

| Mobile and backing | Circulation inertia |
| --- | ---: |
| Lower, upper at 9 | 1.20270–1.20357 |
| Lower, upper at 8 | 1.20070–1.20156 |
| Upper, lower at 9 | 0.99991–1.00008 |
| Lower at half gain, upper at 9 | 3.57537–3.59151 |

These are separate experiments from the [initial delivery response](REGISTERED_INERTIA.md). The reference, available exits and response being differentiated matter. Changing the backing at fixed lower gain shifts the potential by a nonconstant profile of range $1/42$. A separately solved nodal Laplacian gives the same profile.

## Keep the full field in the bound

Use the following estimates at each phase. In the six-dimensional vacuum block let $a$ be its second eigenvalue. The complementary block starts at $d=\min V+\min\nu$ by positivity of the exchange. Its coupling norm to vacuum is at most $b=J\max_s\sqrt{1-\exp(-\|z_s\|^2)}$. In each direction the six destinations are orthogonal and the two directions obey the triangle inequality. Exclude the lowest vacuum vector. On that codimension-one subspace the smaller eigenvalue of the two by two matrix with diagonal $(a,d)$ and off-diagonal $b$ bounds the Rayleigh quotient below. By min–max this gives a lower bound $L$ on the second line.

Let $u,v$ be the lowest Ritz energy and normalized vector. With $r=\|(H-u)v\|$ and $G=L-u>0$, the spectral resolution gives
$$
u-r^2/G\le E\le u,\qquad
\|(1-P_E)v\|\le r/G .
$$
For the first inequality take the expectation of $(H-E)(H-L)\ge0$. The spectrum below $L$ consists of just the ground line. To compute $r^2$, only the hopping $M=J\operatorname{Re}(e^{ix}T)$ leaks out of the projection. Its full squared norm on $v$ is
$$
\|Mv\|^2=\tfrac{J^2}2[1+\operatorname{Re}(e^{2ix}\langle v,T^2v\rangle)] .
$$
Compose the two real displacements **before** projecting. Subtract the squared projected hopping norm and add the squared residual inside the projection. The implementation uses double precision with a $10^{-11}$ numerical allowance on the squared leakage and energy bounds. The checks repeat the energy calculation at larger cutoff and compare the displacement entries with oscillator exponentials. The numerical allowance is not a formal rounding proof.

For each arm $j$ bound the distance of $f$ from its exact ground line by $s_j=\|(1-v_jv_j^\dagger)f\|+r_j/G_j$. After removing the ideal phase, the evolved vector differs from $f$ by at most $2s_j$ and its component along $f$ differs by at most $2s_j^2$. Expanding the cross term bounds the complex return error by $2(s_0+s_x)^2$. This works for the full evolution and for the projected simulation. When comparing simulated counts to the full ground phase, add $t$ times the two energy interval widths to cover the Ritz phase error. The energy enclosures also verify $t|E(x)-E(0)|<\pi$ on the measured settings.

Across four cases, four settings and two signs, Hoeffding gives simultaneous 99% sampling radius $\sqrt{2\log(64/0.01)/2^{42}}$ per component. Add the complex sampling radius to the systematic allowance. A disk of radius $b_*<1$ around a unit phase gives angular error at most $\arcsin b_*$. Reject inconsistent visibility or a turn ambiguity. The decoder uses the counts and error budgets. It never uses the predicted phase as the measured phase.

## From four differences to the derivative

At zero let $G$ be the proved separation. On the complex disk of radius $R=\log(1+0.45G/J)$ the perturbation has norm at most $0.45G$. On the circle of radius $G/2$ about the exact ground energy the resolvent series therefore converges. The isolated projection stays rank one and its analytic eigenvalue varies by less than $G/2$. Evenness and Cauchy's bound control every coefficient.

Average $-2\arg z(x)/(tx^2)$ with weights $(8/5,-4/5,8/35,-1/35)$. These sum to one and cancel powers two, four and six. Add the absolute weighted angular errors and
$$
\frac G{R^2}\sum_j|w_j|\frac{(x_j/R)^8}{1-(x_j/R)^2}
$$
for the remaining series. The latter is below $10^{-7}$ in every case. The tests also evaluate the spectral response sum at degree nine with no applied twist. It lies inside each independently decoded interval.

## Which registered label reaches the line?

Prepare a cycle eigenvector across the three source seats or the three receiver seats, with the [circulation subtraction](REGISTERED_INERTIA.md) leaving vacuum on each word. These are ideal calibrated inputs. The first signed detector alone gives a mixture. The simple ground projection on each input differs from its trial-vector probability by at most $r/G$. For the first charged preparation the source weights are $(0.480807,0.011964,0.011964)$ and the receiver weights $(0.474864,0.010095,0.010095)$ with error below 0.000008 each. All six can reach this **one** line. The line cannot assign three distinct conserved labels. This experiment supplies neither a charged-lepton identification nor a comparison across different total loads.

~~~sh
pkg=model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge
python -B -W error -m "$pkg.loop_scale"
python -B -m pytest -q model/candidate_laws/reciprocal_seam/openwave/row_02/dressed_charge/test_loop_scale.py
~~~
