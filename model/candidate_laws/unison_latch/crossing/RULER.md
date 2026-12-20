# A ruler for the 8–18 crossing

**2a · Observer measurements.** On ordinary Latch opening 202612743,
home 8's second visit and home 18's first visit give words 58 and 22.
They agree that one unit passed from 8 to 18 during the first active
write. The next write gives zero transfer on this seam. From the first two
sets of openings, matched visits, words and closes on all 30 seams,
receiver 8 can recover a kick coefficient and a drift coefficient under
the calibration below. Both are about one third.

**2b · Agreement.** The [ordinary archive](../fit.json.gz) records four
active writes, with the same active journal delivered to all twenty
receivers. [Acquisition](../acquire.py) checked the two legal schedules.
The [reader](ruler.py) selects the unmodified run from the verified
delivery and uses only the first two origin writes. Receiver 18 can
repeat this calculation. It uses neither hand signs nor simulator links.
The preparation number locates the record. No random stream is replayed.
This is a retrospective analysis of one complete L0 settlement.
The second visits depend on earlier outcomes. Conditioning on the
ordinary visit lists keeps this comparison separate from later writes
of the [changed analyser runs](PLAN.md). The two instruments share the
first offers and radial calibration, so their errors can be related.

[Readings and hashes](ruler.json) · [Checks](test_ruler.py) ·
[Archive data](../fit.npz) · [Two clocks](TwoClocks.lean)

## What the closes measure

At each write let $m$ be the incoming central electric reading, initially
zero. Subtract $m$ from the half-sum of the two offers to get $x$.
Their half-difference is $z$. Write $r^2=x^2+z^2$ and $f$ for the
lower-numbered home's signed gain. In units of $1/12$ the assumed
price of the bare transfer is $(m+f)^2-m^2$. The [powered ray](../../unison_clasp/law.py)
adds $1+2|m|$ to its squared radius before paying that price, keeping
the direction fixed. Thus the next central reading is

$$
m'=\mathrm{close}-x\sqrt{1+(1+2|m|-2mf-f^2)/r^2}.
$$

Carry the resulting $m_1$ into the second opening to obtain $m_2$.
On 8–18 these are $-0.980164$ and $-1.100524$. The price, the unit of
gain and the radial response are supplied. This inversion does not
establish energy conservation of the entire repair.

Use the declared port and entrance angle $z\sqrt{(1+1/r^2)/3}$ on
each first opening for $U_0$. Take the normalized [Wilson gradient](../../unison_loom/ACTION.md)
$B(U)$ from the independent [loop reader](../../unison_loom/reader.py).
Let $y$ take the imaginary part of the triplet trace and
$Y=i\,\mathrm{diag}(1/3,1/3,1/3,-1/2,-1/2)$. For the two gain lists
$f,g$, fit common coefficients $b,d$ to

$$
E_1=fY-bB(U_0),\quad m_1=y(E_1),\qquad
m_2=m_1+g-b\,y\!\left(B(U_0\exp(d E_1))\right).
$$

The first equation is linear in $b$. For the second use the observed
$m_1$ as the baseline. Use $0\le d\le1$ and the sufficient weak-field
stability range $0<bd<4/9$ from the [area bound](../../unison_loom/ACTION.md#work-and-stability).
That stability statement concerns the linear source-free approximation.
The comparison above uses the nonlinear gradient.

## Coverage and controls

Allow $10^{-9}$ absolute residual per equation per seam, conditional on
the recorded meter values and exact calibration. This is a numerical
consistency tolerance. Fit $\hat b$ by least squares. If its largest
first residual is $e$, every admissible $b$ lies within
$(10^{-9}+e)/\max|y(B(U_0))|$ of it. The resulting interval is inside
$(0,0.4)$.

For the second equation, each seam sees two pentagons with weight $6/5$.
Each loop has operator norm one, and removing the common trace after
skew projection gives $\|B\|\le 24/5$. The central functional on a
loop has coefficients $2/5,-3/5$ on the two imaginary block traces,
so $|y(B)|\le 2(6/5)(12/5)<6$. For a variation of links this same
bound multiplies five times the largest link variation by the product
rule. The exponential on skew matrices has derivative norm at most
one, by its integral of left and right unitary multiplications.
Consequently $\|E_1\|\le1/2+0.4(24/5)$ and the second residual varies
by at most $64|\Delta b|+30|\Delta d|$ per seam.

Bisect the whole drift interval. Discard a cell only when some residual
at its midpoint and $\hat b$ exceeds tolerance plus both variations.
Use $10^{-12}$ extra numerical padding in each stage and retain the
outer envelope through depth 30. These are floating-point bounds with
explicit padding, without certified interval rounding. Interpolation
inside the envelope gives a checked point with both residuals below
$10^{-12}$. The outward rounded ranges are

| Coefficient | Lower | Upper |
| --- | ---: | ---: |
| Kick $b$ | 0.3333333330 | 0.3333333337 |
| Drift $d$ | 0.3333333106 | 0.3333333564 |
| Product $p=bd$ | 0.1111111034 | 0.1111111189 |

A zero kick misses the first reading by up to 1.042. Zero drift misses
the second by up to 0.466 with the fitted kick. Withhold all 96 noisy
loop quadratures from the fit. Using their specified variance three,
the sums of squared standardized residuals are 31.24 and 49.94 for
48 readings each. The largest absolute deviations are 2.42 and 2.24
standard deviations or less. The zero-drift rival scores **48.88**
on write two. Those noisy loops alone do not favor the fitted drift.
The discrimination comes from the calibrated closes.

## When would this give a distance?

**Conditional geometry.** Give the two writes one common period and
let $P$ denote the distance the proposed gauge signal travels in that
period. The active modular increment $\pi/(6\ln 3)$ is a clock
convention. The [isotropic action](../../unison_spindle/SPACING.md)
assigns a single weight to the kinetic and magnetic terms on the
circumcentric mesh. It gives dual spacing $L/P=\sqrt{2/(9p)}$.
Preserve the total area of the twenty equilateral faces when mapping
to a [round shell](../../unison_spindle/SHELL.md). Place each home at
its face centre direction. The neighbouring directions have dot
product $\sqrt5/3$, hence

$$
R/P=\sqrt{3\sqrt3\,20/(16\pi)}\,L/P,\qquad
D_{8,18}/P=\sqrt{2-2\sqrt5/3}\,R/P .
$$

This gives **radius 2.033462 and chord 1.451168** in those units.
Even the lower chord exceeds 1.45116. A point crossing in one common
period would exceed the flat travel allowance if the gauge speed were
the limiting speed. Independent electric and magnetic weights, a slower
surface mode, contacts at a shared boundary, different clock assignments
or another interior metric can change that comparison. The record
supplies no null echo or unique physical range. No new repair law,
gravity measurement or final OPH law is established here.

From the repository root run
`python -m model.candidate_laws.unison_latch.crossing.ruler` and
`python -m pytest model/candidate_laws/unison_latch/crossing/test_ruler.py`.
