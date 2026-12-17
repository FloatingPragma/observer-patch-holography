# Which clock survives a change of electric field?

**2a · Both readers date all 16 waits.** Six other observers on
a different preparation confirm all 192 forecasts. The three
observers who use ordinary charges also recover the unknown
electric setting. But changing that setting changes the four
frequencies in different proportions. A single clock conversion
fails on this apparatus.

[Settings frozen before sampling](CLOCK_PLAN.md) · [Simulated counts](counts.json) ·
[Results](result.json) · [Date readers](inverse.py) · [Checks](test_clock.py)

## What the two clocks predict

Use the [nine registered observers](PLAN.md) and their [replayed
release](REPLAY.md). The common stop is hidden for each batch.
Repeat it on separate preparations using the same controller.
A list is four consecutive records from release on each local
counter, including waits. Supply the stop and any extra delay
by matching these counts. There is no intervening detector.

* **Ordinary charge.** Homes 1557806147, 1557804352 and
  1557806850 each report the fraction of trials with the
  lower label after 0, 1, 7 or 23 extra lists. The [first
  reader](ordinary.py) keeps every possible wait and exterior
  setting whose twelve predictions lie inside all the intervals.
  There are 4,096 waits and four settings. Each question uses
  $2^{22}$ copies of one sharp word.
* **Four frequencies.** The [second reader](inverse.py) gets
  the electric setting and the phases of four filtered charge
  readings on separate sharp launches. It keeps all waits
  consistent with those phases. It uses no ordinary clock
  totals. Its filters use the calculated spectrum for tuning.
* **Forecast.** Given each answer, predict the other six homes'
  lower frequencies on a new word after 3 and 11 further lists.
  The two clocks must agree before the [scorer](audit.py)
  opens these $2^{18}$-trial counts or the hidden waits.
  The largest absolute miss is .002493 or less at resolution
  .00483. Advancing one list misses 159 of 192 intervals.
  Substituting offset $3-b$ for $b$ misses 155. Each wrong
  account fails at least one question on every date.

All totals are **simulated**. The [sampler](records.py) uses a
binomial draw for a batch of independent questions with a
common marginal probability. No file contains trillions of
detector events. The dates and counts are reproducible, with
no access control on the test data. The claim is about which
arguments each inverse uses. The [forecast](audit.py) uses
the OPH release sector, grouping each whole matching into
orbits of at most eight words. This differs computationally
from composing the Collider columns link by link. Their
probabilities agree to $10^{-9}$ over both complete grids.
Allow $10^{-8}$ per ordinary probability including rounding.

## Error and resolution of the ordinary clock

For a fraction on $N$ trials use
$\sqrt{\log(2\cdot1024/.01)/(2N)}$ plus the numerical
allowance. Hoeffding and the union bound cover all 608
fractions including the controls with probability at least
.99 under the independent trial model.

One ambiguity deserves attention. With offset 1 the midpoint
of the predicted records at 2,618 and 2,895 can retain both
dates under the componentwise intervals. We preserve that tie
in the test. The following stronger bound concerns a separate
decision by nearest Euclidean distance. The smallest distance
between **any** two twelve-rate predictions is above .004458.
The check enumerates all pairs independently of the tree
search. Crossing a particular bisector requires a fluctuation
of at least $m=.004458/2-\sqrt{12}\,10^{-8}$ along a unit
vector. In that projection the sum of squared trial ranges is
$1/2^{22}$ because each coordinate is an independent mean.
The probability of any wrong nearest date or offset in one
batch is at most $16383\exp(-2\cdot2^{22} m^2)<2\,10^{-14}$.
The bound assumes the specified grid and calibration.

## Resolving four frequencies

For each offset let $U$ be the [four matched turns](charge.py)
and $D$ the sum of the four prices pulled back to launch, as
in the [stationary comparison](../../../openwave/row_13/CALIBRATION.md).
Label the four lowest stationary prices by 0 to 3. A phase
ratio $z_i\bar z_j$ contributes at angle $\theta_{ij}$ per
list. The table gives the measured signed angles at the
registered reference settings and the independently calculated
price differences $D_{jj}-D_{ii}$ in the sweep eigenbasis.
The signs follow the selected order of the pair. A real charge
series includes the conjugate as well.

| Pair | Angle at 0 and 3 | Price gap | Angle at 1 and 2 | Price gap |
|---|---:|---:|---:|---:|
| 01 | .72894312 | .286849 | .93450085 | .647925 |
| 12 | .06867496 | .045512 | −.06724075 | .004972 |
| 02 | .79761807 | .332361 | .86726010 | .652897 |
| 23 | .16027215 | .311093 | −.12299562 | .409556 |

These are four readings of three independent differences.
The [receipt](result.json) gives intervals in billionths.
The angle uncertainty there includes rounding. Allow 8,001
billionths for a price difference. The prices use the
declared comparison generator. They were not measured by
an independent calorimeter.

**How to ask one binary question.** Let $p_n$ be the singlet
lower probability after $n$ lists. The [sharp mixture](README.md)
gives a bit $Y$ with mean $(p_n+27)/55$ after complementing
the two negative settings. For added random delay $t$ and
reference $r$ use $f=\cos(rt)$ or $-\sin(rt)$. Report yes
with probability $[1+(2Y-1)f]/2$. The two yes fractions,
centred at a half and multiplied by 55, estimate the real
and imaginary parts of

$$
 R_h=\mathbb E_t[(p_{t+h}-1/2)e^{-irt}].
$$

For the twelve uniform delays in the [plan](CLOCK_PLAN.md)
the filter at displacement $x$ is
$[\sum_{k=0}^{L-1}e^{ikx}/L]^{12}$ with $L=2^{22}$.
The [simulator](spectrum.py) evaluates that finite sum for
all $420^2$ pairs. It uses the nearest unitary to the
rounded Collider sweep and no price selection. Each singular
value differs from one by less than $10^{-11}$. The sweep
agrees with the separate OPH calculation to $10^{-10}$
in Frobenius norm. The two evaluations of the filtered means
differ by less than $10^{-8}$ on the tested delays.

For any other pair the chord to the reference exceeds
$3.62\,10^{-6}$ even with the phase allowance below. The
filter magnitude is at most $(2/(L\,\mathrm{chord}))^{12}$.
The absolute coefficients sum to at most $\sqrt{84}/2$ by
Cauchy on the density and centred detector, whose Frobenius
norms are $1/\sqrt5$ and $\sqrt{420}/2$. Leakage is below
$10^{-8}$. Independently redrawing the delay tag destroys
the correlation. The control mean is then below $10^{-50}$
in magnitude and all four settings admit zero in the samples.

**From readings to waits.** At $N=2^{52}$ attempts per
quadrature, multiply the sampling half width by 55, add
$5\,10^{-8}$ for signal rounding and $10^{-8}$ for numerical
evaluation. Multiply by $\sqrt2$ and add leakage. The resulting
disk radius $b$ is below $3\,10^{-6}$. For a measured complex
value $Z$ the phase error is at most $\arcsin(b/|Z|)$ if
$|Z|>b$. Otherwise retain zero. This clock is expensive. At
$2^{38}$ trials the same bound would exceed the weakest
signal. The longest possible wait including calibration is
$12(2^{22}-1)+2^{25}$ lists.

Measure the phase change between $h=0$ and $h=2^{25}$.
Remove $hr$ and divide the principal remainder by $h$.
The line lies within $5.1\,10^{-8}$ of the reference on
the calibrated sweep, so the residual phase plus errors stays
inside a half turn. Add the measured correction back to $r$.
For each candidate wait the predicted phase advance must
match all four measured changes modulo full turns within
the two phase errors and the accumulated frequency error.
The exercise tests a calibrated filter and its later
forecast. It does not discover a line in an unrestricted
spectrum.

## Can one scale convert the readings?

For each pair allow $a x=\pm y+2\pi k$ with $0<a\le1000$.
Intersect all possible scale intervals, accounting for both
input and output uncertainties. Even permuting the four
readings arbitrarily leaves **no** common scale from the four
stationary price gaps to the angles within any one setting,
or from either outer setting's angles to either inner one's.
The [rational check](test_clock.py) widens each full turn to
[6283185307, 6283185308] billionths and repeats the search.
Reflected settings 0 and 3, or 1 and 2, admit scale one.
This exclusion concerns the four selected differences and
the stated range. Other lines, nonlinear conversions and
larger aliases are outside the test.

**Numerical scope.** The enclosures assume an absolute
residual allowance $10^{-10}$ per unit trial vector on either
sweep and $10^{-9}$ per evaluated price. The direct residuals
are below $10^{-12}$. For a unitary, a residual disk of radius
$\epsilon$ contains an eigenvalue. The 420 trial disks are
disjoint and exhaust the dimension. The nearest trial chord
$g$ exceeds .00007 for all columns and .002 for the first
four. Off the assigned eigenline the norm is at most
$\epsilon/(g-\epsilon)$. Aligning the phase bounds the
column error by $\sqrt2$ times that. Twice the price norm
(below 25 before doubling) times the column error bounds
the shift in a mean price. The first four remain ordered
and below the fifth with these errors. These are numerical
checks under the stated allowances, without interval-certified
matrix exponentials.

**2b · Physical interpretation.** Both readers can date this
controller's matched records. Their forecasts test a change
of detector and preparation in the same apparatus. The
experiment supplies repeatable waits, calibrated field
settings and a finite search range. It leaves the conversion
to proper time unresolved. A common shift of all eigenphases
cancels from every reading. None of these dates supplies
an absolute rest energy, a propagating species or spin.

After the [Collider replay](REPLAY.md) regenerate the two
receipts from the repository root.

```sh
python -m model.candidate_laws.reciprocal_seam_v5.research.holography.singlet_clock.records
python -m model.candidate_laws.reciprocal_seam_v5.research.holography.singlet_clock.audit
```
