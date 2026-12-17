# Two short links predict 350 other charge spectra

**2a · OW-23.** Use only the first home's unpulsed charge counts at
visits 1 and 2 on **two pairs**. They determine a common exchange
magnitude and squared-field price on the short frequency branch.
At visits 103 and 257 all 700 held transfer rates agree within .00000491.
A second test uses **one pair** and cancels an unknown exposure on
each link separately. The inferred electric to exchange ratio is
consistent across two different World displacements. No running is
detected by this comparison.

[Reader](pair_spectrum.py) · [Interval tests](test_pair_spectrum.py) ·
[Registrations](../row_04/pair_sites.json) · [Simulated counts](../row_04/pair_window.json) ·
[Collider spectroscopy](https://github.com/muellerberndt/large-defect-collider/blob/065f49e/science/reciprocal_seam_v5/WORLD.md#2a-and-2b--paired-spectra-in-the-field-archive)

## What is supplied?

Level 202 v5 job `20261216-v5-r13952-02`, shot 0,
[manifest](../../cloud/receipts/level202-r13952/manifest.json) SHA-256
`e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`.
Use the 352 distinct two-single components with zero internal field,
unequal charges and all other enrolled neighbours double. Charge
contrast $q$ is absolute in declared thirds. Each first home asks
whether its charge has changed after its own further contacts on
fresh sharp copies with the exterior held fixed. Retain the electric
link coherently. The later counts are simulated follow-ups.
Repeated preparation, activation, detector calibration and work are
supplied. The two orders exhaust the sharp response for each hidden
colour. No second-home phase experiment enters the estimates.

**2b · Registration.** Subtract the first opening count from the
second at each of the seven [receivers](../world/README.md). All
four near differences have one sign. The three far differences
have the opposite sign for short links and the same sign for long
ones. Their magnitudes are one. Up to sign the four World charts
give displacements $(0,m,1)$ and $(2,m,1)$ respectively, $m=1,2$ on
either lift. Thus the squared Euclidean **display** lengths are
2 and 6 or 5 and 9. The grouping uses no release frequencies.

## A common exposure

On the [registered release](../../SPEC.md#release-and-detection),
exchange changes the link from zero to $\pm q$. In the two-order
subspace the generator after scalar subtraction is
$-gX-χq^2 Z/2$. Allow both coefficients to be unknown. For one
common exposure and constant parameters over visits, write
$ω_q^2=4g^2+χ^2q^4$. Then

$$
p_n=(2g/ω_q)^2\sin^2(nω_q/2),\quad
ω_q=\arccos[p_2/(2p_1)-1]\quad(0<ω_q<π).
$$

Use the lexicographically first short pair for $q=1$ and $4$,
respectively 1510291373–1510291365 and 1510635666–1510630497.
Writing $A=ω_1^2$, $B=ω_4^2$ gives $4g^2=(256A-B)/255$ and
$χ^2=(B-A)/255$. The magnitudes are **.785398182 ± .000000266**
and **.009259188 ± .000000701** in radians per paired visit, the
latter per squared third. Zero of energy, signs and frequency lifts
are not resolved by charge returns alone.

All 60 held $q=3$ links test the interpolation fraction
$(ω_3^2-A)/(B-A)=16/51$. An electric jump linear in absolute charge
would give $8/15$ after its own two-point calibration. It overshoots
every measured gap by more than .00152 radians including uncertainty.
For all 350 pairs outside calibration the late prediction uses no counts
from those pairs. Each residual interval lies inside ±.000074 and includes zero.
An unread order copy after visit 1 misses the visit-257 prediction
by over .0034 everywhere.

## Each pair may have its own clock

Let $p=p_1$, $y=p_2$. Eliminate the phase by the double-angle identity.
The visibility $V=4g^2/ω_q^2$ gives $y=4p(1-p/V)$ and hence

$$
K=(χ/g)^2=\frac{1-y-(1-2p)^2}{p^2q^4}.
$$

This needs $p>0$, a stable repeated turn within the pair and the
two-order model. Even different phase lifts or different common
multipliers of both terms on every pair cancel. Use only the short
$q=4$ reference above. Its $|χ/g|$ is .01178926 ± .000000123.
Given each other home's first rate, the predicted second rate
$4p(1-p)-p^2q^4K$ misses by at most .0000000206. A linear charge
price calibrated on the same reference undershoots each $q=3$
second rate by over .00218 including errors.

| Contrast | Short | Long | Bound on fractional change in $\lvert χ/g\rvert$ from reference |
|---|---:|---:|---:|
| 1 | 33 | 113 | .00255 |
| 3 | 12 | 48 | .000045 |
| 4 | 42 | 104 | .000022 |

In particular a ratio varying inversely with display length predicts
$K_\mathrm{long}/K_\mathrm{short}=1/3$ or $5/9$. All 265 long links
exclude both. These are different homes and orientations, one contact
apart throughout. They share a detector rule and comparison via the
seven receivers. No home in this sample varies its own baseline.
A physical probe scale, direction-independent ruler, separation of
electric from exchange drift without a common exposure, and an onset
at a charged excitation threshold remain open.

**Precision.** The [first-home banks](../row_04/pair_window.py) give
$2^{48}$ trials per rate. For 1,760 rates the simultaneous allowance
$1.75\times10^{-7}$ exceeds
$\sqrt{\log(2\cdot10^4/.001)/(2\cdot2^{48})}+10^{-10}$.
The tests carry these intervals through the formulas using 128-bit
Arb arithmetic. The probability bound assumes independent trials at
each setting. It does not cover changes of the preparation or detector.

From the repository root run

~~~sh
p=model.candidate_laws.reciprocal_seam_v5.openwave.action
python -B -m "$p.pair_spectrum"
python -B -W error -m pytest -q -p no:cacheprovider --pyargs "$p.test_pair_spectrum"
~~~
