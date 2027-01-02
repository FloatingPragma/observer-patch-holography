# Four paths rule out every common relay price

**2b · level-indexed repair v0.1 · bounded Level 202 opening 1486.**
An equal price per receipt and per carried advance worked at
[observers 19 and 40](RATES.md). At 23 it is tempting to date a
payment by what 40 will read, less a constant delay. **No common
nonnegative price at 19 and that relay works with one conversion
across the sequence.** Even a small reset changes the result.
Changing the price at one end or using the last reply actually
received can restore order. Neither supplies a proper clock.
The final law remains open.

[Plan](PATHS_PLAN.md) · [Native books](paths.json.gz) · [Exact check](paths.py)

## What the three observers compare

Use command one, zero shift and route, thresholds 113 and 118.
From first clearance make the five grants in the plan in sequence.
Clear between them without resetting the hands or counts. Each
priority gives the following cumulative numbers of receipts.

| Grant at 21, 38, 10, 3, 8 | At 19 | At 40 |
|---|---:|---:|
| 30, 24, 39, 0, 20 | 23 | 18 |
| 16, 13, 5, 15, 19 | 41 | 26 |
| 4, 16, 41, 23, 1 | 52 | 39 |
| 0, 40, 40, 0, 0 | 60 | 56 |
| 17, 12, 11, 4, 20 | 77 | 65 |

As in the [two-clock comparison](RATES.md), write $X_i,Y_j$
for receipts at 19 and 40, and $x_i,y_j$ for the opposite marks
less the respective opening counts 122 and 121. Write $V_j$ for
completion at 23 of the payout that pays receipt $Y_j$. No intake interrupts that payout. The native archive records
$y_j$ on arrival at 40. At 23 the reader needs access to the
outgoing mark or an equivalent report. The check recovers it
independently from paths into 23 and the opening value there. Subtracting a local initial value instead
only shifts an origin.

The two traversal orders agree. The independent payment recurrence
reproduces all the signed books and both series of marks through
each clearance. Match directed payments by ordinal. Following
those edges and the local orders gives all four predicted paths.
No date of clearance or controller intervention supplies an edge.

| Grant number | $i$ | $x_i$ | $j$ | $y_j$ | Signed path |
|---:|---:|---:|---:|---:|---|
| 1 | 22 | 13 | 16 | 20 | $V_{16}\to X_{22}$ |
| 2 | 41 | 25 | 26 | 41 | $X_{41}\to V_{26}$ |
| 3 | 52 | 34 | 37 | 50 | $V_{37}\to X_{52}$ |
| 5 | 77 | 64 | 65 | 77 | $X_{77}\to V_{65}$ |

## A contradiction from just those paths

Date $X_i$ by $\lambda(i+t x_i)+h$ with $\lambda>0$.
Date $V_j$ by $j+t y_j$. This allows a free origin for each clock
since their difference absorbs every constant delay. Require one
conversion across the sequence. Subtract successive comparisons
to eliminate the origin. In order they require

```math
\lambda<\frac{10+21t}{19+12t},\qquad
\lambda>\frac{11+9t}{11+9t}=1,\qquad
\lambda<\frac{28+27t}{25+30t}.
```

The first two require $t>1$. The last two require $t<1$.
Even adding the same nonnegative gap in each station's local
units between successive purchases cannot help. This adds the same
amount to numerator and denominator of each affected ratio.
Station-dependent gaps, a change of gain or a reset of the relative
origin are different hypotheses.

## How much reset would rescue the common price?

**Arbitrarily little**, if the stations can also allow equal waits
between purchases. At price one use $V_j=j+y_j$, $Y_j=V_j+1/2$ and
$X_i=i+x_i+1\pm\epsilon$. Use plus on grants one and three and
minus elsewhere. Add two units per completed grant at all stations.
This control was chosen after seeing the paths.

At $\epsilon=1/2$ the reader verifies strict order on all signed
paths. Within each grant all dates are in half units, so any strict
gap is at least half a unit. Reducing $\epsilon$ towards zero moves
the X dates together by less than half a unit for any $\epsilon>0$.
Between successive grants the smallest gap starts at one unit and
can shrink by less than one. Thus all $0<\epsilon\le1/2$ work.
At zero the four comparisons tie. A claim about physical clocks
would need independent limits on resets and transit times.

## Which unequal prices survive?

The following analysis came after the forecasts. Use $a\ge0$ at
19 and $b\ge0$ at the relay. Replace $t$ in the denominators by
$a$ and in the numerators by $b$ with no inserted gaps. For the
middle bound to be below both upper bounds requires

```math
99+42a-60b-81ab<0,\qquad
-33+78a-72b+27ab<0.
```

If $b\le1$ the second forces $a<1$, where the first left side is
at least $39(1-a)>0$. Thus $b>1$ is necessary even if 19 may
choose any price and gain.

For the [reciprocal family](RATES.md#why-the-law-forces-reciprocal-weights-in-this-class)
$a=1/b$, **every $b>1$ works on these signed paths**. In the units
of 40 use

```math
X_i=b i+x_i,\qquad Y_j=j+b y_j,\qquad V_j=Y_j-\delta,\qquad
\max(0,3-2b)<\delta<1.
```

Endpoint paths already fit. At $V_j$ the latest reachable X has
index $y_j$ if positive, and its mark from 40 is at most $j-1$.
Any earlier Y has index at most $j-1$. This leaves at least one
unit before $Y_j$ in either case. Conversely a Y following $V_j$
has index at least $j$. For any X with a V predecessor check just
the **latest** such $V_j$. The reader finds $i>y_j$ throughout.
At $b=1$ the only negative values of $i+x_i-j-y_j$ are the two
$-1$ entries in the first and third rows of the path table. Both
have $i-y_j=2$. Raising $b$ adds $(b-1)(i-y_j)$ to each difference.
The specified delay therefore puts every such V strictly before X.
This classifies the reciprocal choices for this test alone. The
reader also checks $b=2$, $\delta=1/2$ directly.

## A local alternative with equal weights

Keep $X_i=i+x_i$ and $Y_j=j+y_j$. At 23 use the latest count from
40 received by completion $V_j$, relative to 122. Call it $K_j$.
At the first launch it is $-1$. Thereafter it is the last reply
index among $1,4,7,\ldots$ strictly below $j$. Observer 40 hears
only from 23, gets no grant, and returns its first payment and
every third thereafter. A return arrives before the next payout.
The order of visits supplies this statement about messages only.

The local date below uses one fraction to order repeated readings.

```math
V_j=y_j+K_j+(j-K_j)/4 .
```

The fractional part lies strictly between zero and one since
$1\le j-K_j\le3$. The choice of quarters is a convention.
The two known counts never decrease. When both stay fixed, the
fraction increases. At a V, the integer part is the sum of the
latest known counts at 19 and 40. An earlier endpoint receipt
has sum at most that integer. An endpoint receipt following V
has sum at least one higher, since it advances its own count.
This proves strict order on the signed paths. It uses no date
from the service schedule. The [check](paths.py) also verifies
the entire order directly, including the opening marks and every
return.

**If every clearance is a shared barrier.** Requiring all dated
events of one purchase to precede all dated events of the next is
stronger. The last date exceeds the next first date by respectively
$5/4,2/4,5/4,2/4$ units. The unchanged alternative then fails.
Adding two units to all three dates per previously reported clearance
suffices. This requires a shared indication of clearance. The added
amount is a supplied convention, with no measured waiting time.

Run `python -IBS paths.py` here. With the native service repeat
`python -IB acquire.py --paths`. The SHA-256 after decompression is
`d3c35f80f8013376a4f4a38ada4fc356f36f0ce5637e9e55a2ef74a18e24001d`.
