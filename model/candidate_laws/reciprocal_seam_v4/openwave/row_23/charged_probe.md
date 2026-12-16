# Can one return bin separate electric price and delay?

**2a · Yes on this four-holder release.** One period on charged and
neutral inputs gives the signed electric coefficient 1/108 per write.
A second period measures a phase accumulated out of sight. Together
they predict a held return of **.374390** for charged inputs and
**.390625** for neutral inputs. Even the neutral response varies strongly
with frequency.

[Rates](charged_probe.json) · [Inversion](charged_probe.py) ·
[Native propagation and interval tests](test_charged_probe.py)

## Four short comparisons

Use the [AD preparation](star_memory.md) on A, B, C, D at Level 202
r3000, release `20261203-electric-seams-v1`, shot 0, seed 2026120202,
manifest SHA-256
`4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`.
The chart supplies the contacts. These are simulated follow-ups with
parked faces and fixed exterior per preparation. Count continuing writes
from release including waits. A period visits BC then AB and CD together.

In order AD, AC, BD, BC, AB, CD the two letters locate the lowers among
two positives. Include the corresponding electric records coherently.
The first, second and fourth inputs have (BC,AB,CD) fluxes
(0,−1,1), (0,−1,−3), (0,3,−3) in thirds. On a separate neutral control
use two uppers among vacancies with all fields and exterior zero.
A (1597177764) and D (1597177739) compare whether both marked stocks
are present. On charged trials P's second field reading after freezing
the terminal stocks gives the same event at code zero. P cannot resolve
the neutral placements.

Prepare AD alone or (AD + ζ j)/√2 for ζ = 1,−1,i,−i. Keep every trial.
Let p₀,p₊,p₋,pᵢ,p₋ᵢ be the AD rates in this order. Then

    R = [(p₊−p₋) − i(pᵢ−p₋ᵢ)]/(2p₀)

is the return amplitude from j divided by that from AD. A common
positive detection efficiency per set of five cancels. A dark count
needs subtraction. All four comparisons use fresh copies, with no
idle arm or phase lock between different stops. Relative input phases
and the transfer of the outer turn to the joined path are supplied.

* Call R on AC and BC after one period A and B respectively.
* Call R on AC after two periods C.
* Call R on AC with only CD released once u. A stays fixed.

## First infer the electric price

Both outer turns are the same symmetric unitary V in the reflected
orders. Put u = V₀₁/V₀₀. Relative to AD the middle turn has prompt
diagonal 1,a,a,t on the first four placements. Thus A=ua, B=u²t.
The prompt ratio A²/B cancels the outer turn. In the
[registered two-order comparison](../../SPEC.md#the-local-comparison)
the electric squares on these placements and the last two are
2,10,10,18,26,26. For exchange g and price χ per square set d=8χ,
ω²=g²+d². Then

    a = exp[−i(g+2d)] (cos ω + i d sin(ω)/ω),    t = exp(−2id).

The neutral control has d=0. Its prompt argument −2g gives g=π/4
on the short branch. The charged minus neutral argument is
2[atan(d tan ω/ω)−d]. For .785 < g < .786 and |d|≤.1 this increases
strictly. Indeed tan ω/ω increases with |d| and lies between 1.26
and 1.30, so the derivative exceeds .45. With common g the measured
difference .04040 gives χ=1/108, agreeing with the separate
[sharp count comparison](../row_26/star_price.md). This tests a
calibrated coefficient of the declared generator.

## Recover a delay without the price formula

Normalize each period by the phase of its direct AD amplitude. Write
v=−u/conj(u), w=1/(1+|u|²). The outer action on the first four
placements is w times the tensor square of [[1,u],[u,v]] in this
convention. Grant the same lossless two-order middle block on AC,AB
and BD,CD, with no mixing of the last two placements. A first
excursion contributes r on re-entry. Each further period away multiplies
it by λ. If the middle block is [[a,b],[b,c]] and the outer phase
on the intermediate is γ in this convention, r=γb², λ=γc.

With D=1+2uA+u²B and F=u+(v+u²)A+uvB, the AD return amplitudes
after two periods from AD and AC are w²D and w²aF+wur. Consequently

    r = w(CD−aF)/u,     λ = −conj(a)r/(1−|a|²).

The second equality follows from orthogonality of the columns.
The charged λ is .676059+.209518i. The first-period price predicts
this same multiplier before using C, by taking γ=exp(−24iχ) times
the inverse phase of V₀₀² and c from the opposite diagonal of the
middle block. The neutral λ is .5+.5i.

For a Fourier weight z per extra period, summing successive returns
gives the connected ratio

    K(z) = [a + zr/(1−zλ)]²/t.

This is the product of the two crossing responses divided by the
two direct responses, with the outer turns removed. It equals one
for a product of two independent diagonal transfers. The frequency
origin uses the direct AD phase on each preparation. On |z|=1 the
ratio has unit magnitude. Substitution gives phase slope
2(1−|λ|²)/|1−zλ|² versus arg z. Its maximum survives even a shift
of the frequency origin. The frequency curve assumes identical
repetitions. The following held test needs only three periods.

| Trial | K(1) | Peak slope | AD rate at six writes, ζ=i on AC |
|---|---|---:|---:|
| Charged | .20231+.97932i | 11.68836 | .374390 |
| Neutral | −1 | 11.65685 | .390625 |

The held rates use calibrated absolute detection. Summing the delays
agrees with direct evolution to 10⁻¹¹. With ±.00001 per probability
about the ideal readings, the interval test gives .0090 < χ < .0095,
peaks in (11.68,11.70) and (11.65,11.67), and held predictions
in (.370,.379) and (.388,.394). These are design tolerances.

**Control.** Multiplying both intermediate outputs by −1 after each
period preserves every first-period placement probability. At four
writes the charged AC plus AD rate changes from .006922 to .180350.
Thus two periods suffice to detect that extra phase with this terminal
bin. This is a sensitivity test outside the registered evolution.

**OW-23 · Limit.** The two preparations have different charge and
exterior. The prompt inversion assumes a common exchange angle.
The delay varies with frequency at fixed price, even without electric
detuning. Independent physical momentum transfer, intrinsic running
and its onset from a lightest charged excitation remain open.

Run `python -m model.candidate_laws.reciprocal_seam_v4.openwave.row_23.charged_probe`
from the repository root.
