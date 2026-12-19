# What can one observer predict before the next opening?

**2a · 2b. Observer 3 on L3-1513001 can use the central field
update to predict three local opening readings on each write.**
The record resolves two independent variations associated with
the loop readings. With a supplied zero it also resolves the
response to net charge. A constant offset can explain most of
that third signal. No individual record here passes the combined
test with a free offset.

This is a finite noisy field measurement. A linear classical
instrument model suffices. Three incident meter directions do
not establish three directions of physical space. Nothing in
this test identifies a third distance, an expansion rate, a
quantum continuum, a particle mass or gravitational attraction.

[Original plan](LOCAL_PLAN.md) · [Fresh test](FRESH_PLAN.md) ·
[Offset extension](OFFSET_PLAN.md) · [Complete scores](offset.json)
· [Reader](local.py) · [Independent checks](test_local.py)
· [Reproduction](REPLAY.md)

## Evidence on separate histories

All spheres are full ordinary Thread settlements, with 1,280 homes.
The first three use the prior archives. The next three used fresh
random starts and a receiver chosen at preparation, the lowest address
whose initial load differs from one. The final two are further
readings of **one known long history** after the three fresh failures.
Home 3 meets the same preparation rule. Home 201 maximizes variation
of its opening load over time among 1,280 homes. Selection used
comparison words alone. The experimenter made this last choice
from a sealed delivery. The observer needs no other home's
measurements to make any of the forecasts below.

| Sphere | Home | Active writes | Charge z | With offset z | Rank log bound | Squared error / count |
|---|---:|---:|---:|---:|---:|---:|
| 1503001 | 0 | 272 | 1.53 | 1.53 | −3.97 | 785.4 / 816 |
| 1513001 | 0 | 4,518 | 3.26 | 3.32 | −34.69 | 13,446.7 / 13,554 |
| 1663001 | 0 | 443 | 8.21 | 3.33 | −3.09 | 1,319.4 / 1,329 |
| 1713001 | 2 | 217 | 4.04 | 0.14 | −0.03 | 684.9 / 651 |
| 1713002 | 1 | 185 | 4.04 | 1.44 | −0.17 | 572.1 / 555 |
| 1713003 | 0 | 113 | 2.65 | 0.45 | −0.45 | 326.4 / 339 |
| 1513001 | 3 | 4,518 | 23.91 | 0.72 | −33.26 | 13,529.6 / 13,554 |
| 1513001 | 201 | 4,518 | 2.57 | 2.66 | −32.60 | 13,528.4 / 13,554 |

A positive charge score of at least 4 and a rank log bound below
$\log 0.001=-6.91$ are required together. Unit calibration also
requires absolute normal scores below 4. These last checks are
compatibility tests. The variance is supplied by the instruments.
The raw previous loop control misses the rank threshold everywhere.
The [fresh results](fresh.json) include one individual residual above
four standard deviations on 1713001. None of the three fresh
receivers resolves both loop directions by this test.

**Offset sensitivity.** Home 3 spends 4,490 of its 4,518 openings
away from its original load. With known zero the charge gain is
$1.070\pm0.045$ (one standard error). Allow a constant offset and
it becomes $0.405\pm0.559$. This is a lack of discrimination.
The recorded chronology alone should tell us whether we have
enough variation to attempt this comparison.

For the total of the three meters, the noise variance is 9.
Let $q_t$ be net load change before opening $t$, and
$J=\sum_t(q_t-\bar q)^2$. After removing an unknown constant,
the standard error is $3/\sqrt J$ and the expected score at
unit response is $\sqrt J/3$. Thus **144 units of centered
exposure give an expected score of four**. This is a power
calculation, not a barrier to an individual score exceeding four.
[Every home's numerator](offset_view/manifest.json) on the
long archive is stored as $T J$ with integer arithmetic. Even
the maximum $J=85.40$ gives an expected score of only 3.08.
The threshold for 90% power at this one-sided cut is about
252 units. More time at constant load adds little information.

## What is local?

At opening $t$ let $O_t$ be the vector of the three pair averages,
with signs oriented positively for gains to this home. Let $g_t$
be its three gains during the write. Each is the change of its
own load in a contact word, looked up by partner. Neighbor order
can change. Each edge belongs to two incident corner loops.

In a corner report, take the imaginary components of the two
block traces, $I_3,I_2$. Its contribution to the next opening
mean on one seam is

$$
  \pm\frac{2}{m}\frac{2I_3-3I_2}{5}
$$

where $m$ is the length of the ring. The sign is negative for
a loop leaving the home by that seam and positive on entry.
The [connection update](../../unison_loom/connection.py)
takes the trace-free anti-Hermitian part of the loop sum.
Cyclic permutation within each block preserves the trace, the
reverse traversal changes its sign, and the derivative weight
$6/m$ times the step $1/3$ gives $2/m$. The gain impulse has
unit central trace. Thus each column of the signed matrix $M$
of factors $\pm 2/m$ sums to zero. Write $f_t$ for the measured
three-component contribution summed over corners. The known
geometry fixes this operation.

At each opening predict

$$
  P_t=\sum_{j<t}(g_j+f_j).
$$

No meter on write $t$ enters $P_t$. The first forecast is zero.
The measured transfer sum telescopes to $q_t$ in the sum of the
three channels. This connects a local comparison to the
[whole-delivery identity](../radial/README.md). Each active
increment of this home is $\pi/(6\log 3)$ on its modular reference.
A sealed replay checks the same forecasts in order. A prediction
before the next write does not require knowing when consent occurs.

## Noise, timing and identifiability

Use the ideal independent Gaussian detector of the
[actual dynamics](../../unison_shuttle/law.py). Condition on the
initialization, opening differences, closing errors and resulting
comparison path. The average and difference errors are independent.
Only the differences enter link initialization and offer rankings.
Closing readings drive later appointments. Neither the opening
average errors nor the loop report errors drive them or determine
consent. Thus these latter errors remain independent given the
path, even for the receiver selected by exposure. Conditioning on
all observed meter values or their commitments would spoil this
argument. This is an instrument assumption in real arithmetic.

Each average has noise variance three. The measured loop impulse
has error covariance $(39/25)MM^\top$, with one zero eigenvalue
and two positive eigenvalues $v$. For a tie use the orthonormal
directions proportional to $(1,-1,0)$ and $(1,1,-2)$ in ascending
seam order. Let $K$ be the strictly lower triangular matrix of ones
below the diagonal. For each eigenaxis the error $O-P$ has covariance
$3I+vKK^\top$. The [forward check](fresh.py) whitens it sequentially.
Older forecast errors enter only the whitening. The sum of the
squares has a chi-square reference with three times the number of
active writes. This describes repeated meter errors on the same
path. It gives no posterior probability conditional on the complete
noisy loop reports.

**Rank.** Could a single fixed direction in the plane explain the
mean, even allowing any constant and fixed linear combination of
the three cumulative transfer series? For each plane axis weight
the cumulative measured loop series by the inverse of its error
covariance above. Project off those four nuisance columns and take
an orthonormal basis for the two remaining time series. Project
the two opening series onto that basis and divide by $\sqrt3$.
Under the null some unit vector in the plane leaves only standard
Gaussian noise on these two coordinates. Its squared length is
chi-square with two degrees of freedom and bounds the smaller
squared singular value from above. The reported log tail bound
is therefore $-s_{\min}^2/2$. This is a retrospective test.
It allows a rotating signal with just one underlying driver.
Only the fixed missing direction is excluded.

**Scale.** On one plane axis write $y=O-Kg$, $x=Kf$ and
$W=vKK^\top$. For coefficient $b$ the residual $r=y-bx$
has covariance $V=3I+b^2W$ under the hypothesis. The corrected
instrument $w=x+bWV^{-1}r$ has zero covariance with the residual,
so they are conditionally independent by Gaussianity.
The score $w^\top V^{-1}r/\sqrt{w^\top V^{-1}w}$ is standard
normal. At home 3 the unit scores are 0.64 and 1.63. For zero
loop response the two residual sums are 54,781 and 32,745 on
4,518 samples each. For reversed response they are 5,357 and
5,437. The [full report](offset.json) distinguishes these size
checks from the signed scores. The detector law, central scale,
zero and chart are supplied. Only the measured comparisons test
their predictions.
