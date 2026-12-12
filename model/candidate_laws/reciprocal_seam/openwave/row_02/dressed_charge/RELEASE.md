# A charged release without a prescribed path

Observer 10 prepares a negative weak single. Receivers across the enrolled Level 1 chart compare where they find it and the sign of the current following a phase change on one bank of addresses. In the calculated low line the inverse response is **1.2118 to 1.2616** at the declared unit gain. Exchanging a spectator at 75 with the neutral partner at 11 moves the interval to **1.0895 to 1.1219**. The address plate and the neutral calibration are unchanged. This reading depends on the backing charges.

## Source and clock

The archive is `20261203-electric-seams-v1/level1`, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. The [input checks](field.py) bind the full journal and all 105 enrolled links. The strict input at 10 and 11 is double and vacancy. The partner's upper flag selects the lower at 10 with probability one half. The replica has three compensating colours at 75, 76 and 77. All other mobile sites start vacant. The positive and negative readings are in electric thirds. The [Collider check](columns.mjs) compares all four signed strict terms, both directions, the lower and the upper control on each of 93 usable links, including the inverse exchanges. Its sharp increments are relative to the starting flux. Absolute Gauss balance uses the background below.

At every available position $i$, let $V_i=\|D^+\rho_i\|^2/36$, where $D$ is outward divergence and $D^+$ its Moore-Penrose inverse. The electric profile has the prescribed charge sums and zero circulation. It minimizes squared flux by orthogonality. Hold the four occupied spectator seats fixed. All 76 remaining positions belong to the component of 10.

On one matched apparatus the neutral dimer calibrates the exchange rate. Observer 10 counts steps of local duration $h=1/3$ in that calibration. This schedule and the clock transfer to the field are supplied. The angular rate $\nu_k=\theta_k/h$ uses the [principal free turn](ECHO.md) in each of 26 modes. Other lifts are [experimentally distinguishable on a continuously open contact](DIMER.md). The longitudinal phase uses the seam-local quadratic in [c4](../../../SPEC.md) with no linear additions. The activation has no extra load cost. The continuous simultaneous exposure to the field and the odd swap projectors defines this instrument. The [sequential exposure](PATH_CLOCK.md) is a different instrument.

## Coupling from the seam readings

Let $U$ diagonalize $A^{-1/2}C^TCA^{-1/2}$ on the positive modes of squared frequencies $\lambda$. Set $R=CA^{-1/2}U/\sqrt{\lambda}$ columnwise. The measured chart gives $RR^T=I-D^+D$. A lower moving along an oriented seam $s$ adds three thirds there. After removing the new minimum longitudinal profile, the remaining impulse is its transverse projection. For one mode the conserved form is
$$
\lambda(q-h\Phi/2)^2+(1-h^2\lambda/4)\Phi^2 .
$$
A sharp electric kick shifts the first coordinate at fixed conjugate momentum. With $\kappa=18$ and $\Omega_k=\sin(\theta_k)/h$ its real coherent displacement is
$$
z_{sk}=3R_{sk}/\sqrt{2\kappa\Omega_k}.
$$
Reversal negates it. The coherent field vacuum has the c5 covariance. At delays 0, 1, 4 and 7 the centered electric comparison from the Collider step agrees for all 105 by 105 input and output choices with $3R\cos(n\theta)R^T$. This checks relative signs beyond the one-link occupations.

For $F=\sum_k\nu_k a_k^\dagger a_k$ and real Weyl shift $W(z)=\exp(z\cdot(a^\dagger-a))$ use the quadratic form
$$
\langle H\rangle_\psi=\sum_i\langle\psi_i,(F+V_i)\psi_i\rangle+
\frac J2\sum_{i\to j}\|\psi_j-W(z_{ij})\psi_i\|^2 .
$$
Each undirected link occurs once. This choice normalizes a stationary neutral uniform launch to zero. An added common energy per carried stock cancels in the parked comparison.

## Bounding every photon occupation

The [calculation](release.py) uses a trial space $P$ with zero or one photon over all modes at each position. Put $Q=1-P$, $A_0=PHP$, $B=PHQHP$. Matrix elements follow by differentiating the coherent overlap. In vacuum and one-photon order the compression of a translation is
$$
e^{-\|z\|^2/2}\begin{pmatrix}1&-z^T\\z&I-zz^T\end{pmatrix}.
$$
Only hopping leaves $P$. Compute its square by composing the translations first, then subtract the square of the compressed hopping. Real displacements commute. This gives $B$ including the complete high-occupation contribution.

Positivity of the swap term gives $QHQ\ge aQ$ with $a=\min V+2\min\nu$. Let $u_k$ be the two lowest ordered Ritz values. For $\lambda\le u_k<a$ the Schur complement of $H-\lambda$ is bounded below by
$$
A_0-B/(a-u_k)-\lambda.
$$
Completing the square in $Q$ preserves the count of negative directions. The $k$th eigenvalue of $A_0-B/(a-u_k)$ therefore bounds the corresponding true energy below. The Ritz value bounds it above. The implementation uses the first-excited ceiling for both counts and tightens the ground estimate with its own ceiling. The bounds leave a gap above the simple ground line.

For a normalized lowest Ritz vector $f$ write the exact ground as $bf+r+y$, with $r\in P$ perpendicular to $f$, $y\in Q$. Write $u=u_0$. An independent variational check on $A_0-B/\eta+ff^T$ gives $B\le\eta(A_0-u)$ on the perpendicular space. There the projected eigenvalue equation and Cauchy-Schwarz give
$$
\|(A_0-u)^{1/2}r\|\le\sqrt\eta\,\|y\|,\qquad
\|y\|\le\sqrt{f^TBf}/(a-u-\eta).
$$
Indeed the coupling from $r$ in the second equation is at most $\eta\|y\|$. Use $u_1-u$ to bound $\|r\|$ and combine the two orthogonal errors. The simpler variational bound on squared sine is $(u-l_0)/(l_1-l_0)$ for the two lower bounds $l_k$. The smaller estimate applies.

For the sharp input $w$ at 10 with vacuum, solve $(A_0-u)t\simeq w-ff^Tw$ on the perpendicular space. The overlap error $|\langle w,r\rangle|$ is bounded by
$$
\sqrt{t^TBt}\|y\|+
(\|w-ff^Tw-(A_0-u)t\|+(u-l_0)\|t\|)\|r\|.
$$
This follows by applying the projected equation to $t$. Include $|b|\ge\sqrt{1-\|r\|^2-\|y\|^2}$. The resulting input weight is between 0.00070984 and 0.00112729 in the first preparation. [Untruncated positivity argument](IDENTITY.md) · [Independent dense oscillator checks](test_weigh.py)

## How to hold the line

Use four uniform, coherent duration registers, each from zero through $N-1$. For a total $n$ given by their sum, keep the initial word parked for $4(N-1)-n$ steps **before** releasing for $n$. All branches end at the same clock reading. The initial word is an eigenvector of the parked Hamiltonian at energy $V_{10}$. Apply a scalar phase for the predicted midpoint minus $V_{10}$ per release duration and project the registers back onto the uniform vectors. This realizes four powers of the same relative spectral filter. Switching a delocalized word back to a parked Hamiltonian between projections would give a different operator. The tuning is a prediction from the calculated interval. Acceptance by itself cannot establish an energy origin.

For midpoint $x$, half-width $w$ and $\delta=l_1-x$, a successful projection multiplies spectral weights by the fourth power of the squared normalized Dirichlet sum. The lowest line retains at least $\operatorname{sinc}^8(Nhw/2)$. Between the first excited bound and $x+2\pi/h-\delta$, the factor is at most $[N\sin(h\delta/2)]^{-8}$. Count the entire higher tail as possible aliases.

The [alias calculation](clock.py) bounds that tail by the sixteenth moment about 3 divided by the sixteenth power of the cutoff minus 3. Shift the moment center with any change of energy origin. To bound $(H-3)^8w$, group paths by endpoint and accumulated real translations. In a translated frame $z$ the free term adds the scalar $\nu\cdot z^2$ and a linear coefficient $\nu z$. The shell of total occupation $m$ has diagonal energy in $[m\min\nu,m\max\nu]$ before scalar terms. Raising and lowering have norms bounded by $\|\nu z\|\sqrt{m+1}$ and $\|\nu z\|\sqrt m$. Hopping changes the word of translations. Sum norms for interfering paths and squares for orthogonal endpoints. Starting with vacuum, eight applications reach at most degree eight in these translated frames.

The accepted base ensemble has excited weight at most $1.47\times10^{-8}$. Any subsequent holding duration preserves that bound. The table gives probability intervals on this ensemble. The three-link bank uses minimum route length on the original enrolled graph. Its label makes no assertion about physical distance.

| Preparation | Line relative to parked 10 | Within three links of 10 | Inverse current response |
|---|---:|---:|---:|
| Partner 11, $J=1$ | 0.01498 to 0.01515 | 0 to 0.03441 | 1.2118 to 1.2616 |
| Partner 75, $J=1$ | 0.04816 to 0.04837 | 0.49317 to 0.52135 | 1.0895 to 1.1219 |
| Partner 11, $J=1/2$ | −0.01952 to −0.01947 | 0.19722 to 0.34229 | 2.5720 to 3.2901 |

The first two use $N=16384$, the last $N=131072$. The [receipt](weigh.json) separates the predicted probabilities, leakage bounds and finite-count allowances. These are floating-point estimates of the analytic bounds. They are neither interval-arithmetic certificates nor acquired detector counts.

## What the impulse weighs

Let $X$ indicate odd route length from 10. Apply opposite phases $\pm\pi/2$ on that bank and compare $i[H,X]$ on fresh accepted copies. Half the difference of the means is the expectation of $M=[X,[H,X]]$. This follows by expanding the two phase plates. On a stationary input the mean velocity at phase $q$ is $\langle M\rangle\sin q$ and the work is $\langle M\rangle(1-\cos q)$. Inverse response uses one bank step and the neutral exchange time. The [three disjoint-contact panels](MOMENTUM.md) measure this mean with bounded outcomes.

On the trial vector let $m=\langle M\rangle_f$, $\sigma=\|(M-m)f\|$ including the full complement on the 81 crossed contacts. For angle sine below $s$ and herald error $\epsilon$, the response error is at most $2s\sigma+s^2(\|M\|+|m|)+2\sqrt\epsilon\|M\|$. Independently, spectral resolution of the double commutator gives $\langle M\rangle_g\ge 2(l_1-u)p(1-p)$ for exact ground bank weight $p$. With 100,000 accepted copies per sign the Hoeffding allowance for the three comparisons together at 99% is $\|M\|_{\rm bound}\sqrt{\log(600)/100000}$. The distinctions survive that allowance.

The gain control preserves all links, charge increments and the neutral clock. The backing control moves one colour while preserving the charge inventory and mobile graph. A current masquerading as a conserved momentum would violate the [observed-bin inequality](MOMENTUM.md) here. A velocity in physical distance per proper time requires an additional ruler and clock transfer.
