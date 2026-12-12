# Does the passive receiver's clock shift?

**The source changes the strengths of two lines. The existing line keeps its frequency at order $\epsilon/R$ in this comparison.** A small applied clock-rate change gives a separate signal that a five-reading test resolves. The test uses the same passive receiver B and its charge reports. It concerns one receiver before any feedback from a surrounding medium.

[Source and receiver](../NOTE.md) · [History and order of limits](../LIMIT.md) · [Finite replay](hand.py) · [Charge probabilities](readings.json) · [Tests](test_hand.py)

## One phase and one reading

Keep the actual lowest mode of the [90-word opening](../../../../../../row_26/vacuum_release/retarded/clock_pair/shield/band/NOTE.md), all incident contacts and the c5 blank. After the paired opening record B takes $g$ units of material exposure per field comparison. At a selected delay apply a local dipole phase $\exp(i\phi Q)$ and measure the sector of the two lowers on a fresh copy after elapsed exchange time $t$. Give the three sectors scores $-1,0,1$. The phase can be imprinted by the product of local charge phases in the [dipole test](../../../../../../row_26/vacuum_release/retarded/cold/source/stress/NOTE.md), with the corresponding sign convention. Read only at the end. No field clock is paused during the waits.

Take the remote derivative and regular-plane range limit first, then the weak-contact limit at bounded elapsed exchange time, as in [the response proof](../LIMIT.md). A reading at $t$ uses the nearest number of comparisons to $t/g$. The [full computation](hand.py) evolves all 90 amplitudes of the resulting isolated generator. It does not estimate the error for a particular positive $g$.

Write $F$ for the calibrated hop visibility, $s=\sqrt{1+2F^2}$, $X=(s+1)/2$, $Y=(s-1)/2$, $a=(1-1/s)/2$. The projection of the opening and the charge phase preserves the three colour-uniform sums. The only nonzero squared transition elements of $Q$ are $a$ at $X$ and $1-a$ at $Y$. To retain exactly the stationary part, assign equal weight to the eight delays
$$
 d=\pi(i/X+j/Y+k/(X+Y)),\qquad i,j,k\in\{0,1\}.
$$
For each off-diagonal pair in the energy basis one factor of the average is $(1+e^{i\pi})/2=0$. This removes the imaginary antisymmetric variation from the remote history too. The eight settings use the independently calibrated gaps. The signed comparison does not require a thermalization claim.

Let $r(\phi,t)$ be half the difference of mean scores for opposite signs of the phase. Score differences in the opening have magnitudes at most two, so the derivative at zero phase is exactly
$$
 u(t)=(1-\sqrt2)r(\pi/2,t)+2r(\pi/4,t).
$$
Expanding $i\langle[Q(t),Q]\rangle$ on stationary weights $p_0,p_1,p_2$ gives
$$
 u(t)=2a(p_0-p_1)\sin(Xt)+2(1-a)(p_1-p_2)\sin(Yt).
$$
Thus the susceptibility in the [pilot experiment](../NOTE.md#the-second-line-matters) and this clock use the same transition strengths. The tests reconstruct its four susceptibility values independently from the first two nonzero time samples.

## What A changes

Divide the derivative at zero source rate by $\eta(b\cdot N)^2/R$ for a nonzero projection as defined in the [history proof](../LIMIT.md). Its stationary weight change at B is $(-2a,2a,0)$. This is a representation of the leading response on B's comparisons. In these units the two predictions are
$$
 u_0(t)=2a\sin(Xt),\qquad
 \dot u(t)=4a[(1-a)\sin(Yt)-2a\sin(Xt)].
$$
The second term changes even though the locations of the poles of the susceptibility stay fixed.

**Finite local calibration.** After the ordinary cold opening, apply either sign of a second phase $\theta$ with equal probability **before** the delay on separate calibration copies. With $\lambda=1-\cos\theta$, the stationary middle and upper weights are $a\sin^2\theta$ and $a(1-a)\lambda^2$. This follows by expanding the phase as $I+iQ\sin\theta-\lambda Q^2$. The derivative in $\lambda$ at zero therefore gives exactly the transfer above. Since the response is quadratic in $\lambda$, recover this derivative by taking $-3,4,-1$ times the readings for $\theta=0,\pi/3,\pi/2$ respectively. This calibration simulates the prescribed change on B. The evidence that A produces it is the separate [retarded calculation and its finite parity checks](../NOTE.md#the-observer-comparison).

## Five readings distinguish a rate change

Keep the time spacing fixed by the original hand. Define
$$
 D_z v(t)=v(t+1)+v(t-1)-2\cos(z)v(t).
$$
Then $D_YD_X$ annihilates any mixture of the two lines and in particular $\dot u$. By contrast a fractional change $h$ of B's exposure rate after the dipole phase changes the original reading to $u_0((1+h)t)$. The derivative after filtering is
$$
 -8aX\sin X\,(\cos X-\cos Y)\sin(Xt).
$$
Indeed $D_X(t\cos Xt)=-2\sin X\sin Xt$. This derivative is nonzero at $t=2$. The central test there uses times 0 through 4.

Fit just the two strengths at times 1 and 2, holding back times 3 through 7. On the three preparations the maximum held error in mean score derivative is below $10^{-12}$. The control uses two actual fractional changes $h=\pm 0.01$ and divides their difference by 0.02. The table shows predicted ensemble means.

| Centre | Transfer before filtering | Filtered transfer | Filtered rate control | Rate derivative at zero |
|---:|---:|---:|---:|---:|
| 2 | +0.265543 | 0 | +0.669648 | +0.670602 |
| 3 | +0.813360 | 0 | −1.184647 | −1.184808 |
| 4 | +0.897633 | 0 | −1.202148 | −1.204853 |
| 5 | +0.502286 | 0 | +0.641932 | +0.641518 |

The computed filtered transfers have magnitude below $10^{-12}$. If each input mean has absolute error at most $e$ and all settings are exact, each impulse has error at most $(1+\sqrt2)e$. The five-reading filter costs at most another factor $4(1+\cos X)(1+\cos Y)$. Forming the local transfer costs a factor eight or the rate comparison a factor 100, respectively. No shot count or finite-rate accuracy is inferred from arithmetic precision.

The $Y$ line has zero strength on the original ground preparation. A shift only of this newly visible line would be invisible at first order there. On the $\pi/3$ calibration its strength is 0.178635 and the $X$ strength is 0.266318. Separate frequency changes then have filtered signatures proportional to $\sin Xt$ and $\sin Yt$, linearly independent at centres 2 and 3. The calculation establishes fixed gaps for the transfer in the isolated weak limit. It makes no claim about an $O(\epsilon\rho)$ clock correction from a gas of receiver density $\rho$, a different ordering of limits, or a universal proper time.

From RER run

~~~sh
p=model.candidate_laws.reciprocal_seam.openwave.row_27.phase_source.stationary.medium.autonomous.clock
python3 -B -W error -m "$p.hand" --verify
python3 -B -W error -m pytest -q -p no:cacheprovider model/candidate_laws/reciprocal_seam/openwave/row_27/phase_source/stationary/medium/autonomous/clock
~~~
