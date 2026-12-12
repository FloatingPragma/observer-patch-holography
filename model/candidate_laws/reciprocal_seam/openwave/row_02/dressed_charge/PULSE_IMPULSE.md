# What moves when the observer pushes the same charge?

**The five packets have a positive common half-gap and different signed responses to a kick.** The receivers account for the entire measured energy difference with the alternating electric supports and the calibrated exchange. A deliberately added release energy of 1/32 is visible. An energy attached equally to the measured and parked stock cancels. This test leaves the free electron rest energy undetermined.

[Simulation](pulse_impulse.py) · [Independent checks](test_pulse_impulse.py) · [Pulse and source](PULSE_RECOIL.md) · [Observer 228's impulse method](../../row_26/vacuum_release/recoil_mass/README.md) · [Subtracting the measured guide contribution](../field_mass/README.md)

## Two independent readings

Reuse the 2661–2663 sharp partners, all five preparations and the 72 records of [the finite collision](PULSE_RECOIL.md). Source level 4, seed 2026120113 of `20261203-electric-seams-v1`, observations manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. On fresh replicas the upper goes back to 2682. This transposition preserves the final electric readings because both endpoints are neutral. Check every possible pair of positions against the same mobile preparation. Compensate the routing phases. The following comparisons use the existing lower density including every upper outcome.

On one bank let the 132 Fourier ports report $A=\langle\cos p\rangle$ and $v=\langle\sin p\rangle$. On a second bank use the [electric phase imprint](RECOIL_CLOCK.md). Use zero, nine and eighteen tilted holds with the **same supplied phase compensation** against the nine-hold setting. This gives kicks $k=-1/2,0,1/2$ radians per seat. Park the electric evolution for the terminal half-exchange test. Choose the even or odd matching with equal probability. On every active bond apply a half exchange at neutral exposure $\pi/2$. Score a right result as +1, a left result as −1 and an unmatched end as zero. Keep both link writes.

For adjacent dressed amplitudes $a,b$ the right and left probabilities are $|b+ia|^2/2$ and $|a+ib|^2/2$. Averaging over the matching gives the sum of the imaginary nearest-neighbour products. Padding with zeros at the Fourier detector prevents an extra closing bond. Consequently the score obeys
$$
v(k)=v\cos k+A\sin k,\qquad
\frac{v(k)-v(-k)}{2\sin k}=A .
$$
Linearity keeps the relation for the mixed input. This measures the instantaneous inverse inertia in phase and seat units for the stated gain. The incoming even-only packet has $A=0$ exactly. A negative slope after collision does not imply a negative rest mass. It tests a finite packet on an open guide, without adiabatic selection of one stationary branch.

| Incident $r$ | Occupied gain | Inverse from two kicks | From Fourier ports |
| ---: | ---: | ---: | ---: |
| 1/18 | 1 | −0.045582 | −0.045582 |
| 1/4 | 1 | −0.099889 | −0.099888 |
| 1/2 | 1 | −0.175430 | −0.175431 |
| 1 | 1 | −0.292535 | −0.292533 |
| 1/2 | 1/2 | −0.242581 | −0.242580 |

## Remove the measured support work

The sharp seat totals are 238 and 235 in squares of electric thirds. Keep the end probability $b$, odd probability $o$ and charged first moment $u$ on independent banks. Relative to the parked first seat, with the same neutral subtraction as the pulse clock, the exchange contributes $-A-b/2$. A decrement $d$ on odd seats contributes $-do$. Thus $-(u+A+b/2)/o$ measures the decrement. The intersection of all five intervals is **0.083293 to 0.083368**, containing $(238-235)/36=1/12$. The measured support difference alone gives the observed half-gap $1/24$.

The residual $u+A+b/2+o/12$ is within 0.000005 of zero. It falls below −0.03 if one pretends the electric reading is uniform. Add a comparison phase corresponding to 1/32 on the active arm alone. The returned residuals run from 0.031246 to 0.031253. This control tests the detector's sensitivity to a differential cost. It supplies no calibration of a common energy per load.

Use seeds 26612682 through 26612686. The 19 real scores per setting comprise two Fourier means, three kicks, two populations and six delay signs for each energy comparison. With $2^{42}$ simulated samples per panel the simultaneous 99% Hoeffding radius for a signed mean is $\epsilon=\sqrt{2\log(19000)/2^{42}}+10^{-10}$. Halve it for probabilities. Allow $\epsilon/\sin(1/2)$ for the inverse. The residual radius is below 0.000019 including the [six-delay expansion](PULSE_RECOIL.md#clock-and-counting-errors). The added control shifts the clock eigenvalues upward by 1/32. The base spectrum lies in $[-1-1/12,1]$ so both comparisons remain inside the expansion range.

The [reproduction commands](README.md#reproduction) emit all counts. No trial is a laboratory measurement.
