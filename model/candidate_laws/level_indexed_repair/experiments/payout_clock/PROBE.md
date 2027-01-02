# Two comparisons at one detector

**2a and 2b · level-indexed repair v0.1 · bounded Level 202 opening 1486.**
An independent detector at 23 could reject either proposed clock
without measuring a duration in seconds. Each clock predicts an
equality on a different pair. **The service supplies the triggers.
The probe readings remain to be measured.** The final law remains open.

## What to compare

Use the [short purchase](../../openRSI/thermal/shells/EXTRA_TEN.md)
with 40 units each at 21 and 38 and no extra unit at 10. Use command
one, shift and route zero, thresholds 113 and 118, first clearance.
The [check](conversion.py) uses the first nine of twelve launches
at 23 in each receipt priority. These comparisons were chosen after
reading the books.

Write $V_j$ for completion of payout $j$ that pays 40.
Test four intervals $I_j$ from $V_j$ to $V_{j+1}$. On separate
copies start the same detector at the earlier trigger and read it at
the later one. Give the detector no access to the book, marks or
interval label. Its preparation, isolation, local evolution, stopping
and readout must be the same each time. The test assumes these can be
implemented without changing the intervals.

| Pair | Compare | Fixed positive prices per signed entry at 23 | Carried mark at 23 |
|---|---|---|---|
| A | $I_2,I_6$ | Equal | $1,1+3t$ |
| B | $I_4,I_5$ | $C,F$ with $F/C<62/177$ | $1,1$ |

Use one unit per receipt at 40 and $t\ge19/20$ per raw advance,
with constant conversion as in the [date test](CONVERSION.md).
This includes both earlier prices and the entire [finite interval](RATES.md)
if transferred. For the marked rule the launch date differs from
the corresponding receipt date by a constant. The marks reaching
40 are 120, 123 and 126 in blocks of three. Under signed prices,
**the entire ordered word** between the triggers agrees in A.
Equality there also holds for any rule assigning duration from
that word alone. A starting memory could distinguish the intervals.

With any stable detector whose response depends only on duration
for a fixed setting, a changed distribution in A rules out the
signed prediction. A change in B rules out the marked prediction.
Both can fail. Equal distributions can arise from an insensitive
or periodic detector.

A detector with a strictly increasing mean response over the
relevant range would suffice. Signed prices predict $I_4>I_5$
and $I_2=I_6$. The marked rule predicts $I_4=I_5$ and $I_2<I_6$.
The response curve need not be known to test those orders, but
finite errors can hide them. A difference in start or stop latency
between otherwise equal intervals can also imitate a duration
difference. Check the triggers independently before interpreting
either comparison.

## Why the signed dates separate in B

Use the [three-stop proof](CONVERSION.md#three-stops-with-no-supplied-mark-reference)
with $p=1,q=t$. Let $x,y,z$ price receipts from 38, 10 and 40,
and $s$ sum the three issue prices. Reading the words gives

```math
C=s+2x+z,\quad F=s+2x+y,\quad
W=(V_8-V_2)/2=3s+13x/2+3y/2+z=3(1+t)+\tau/2.
```

The reply brackets for $V_2,V_8$ give $|\tau|<1$.
For $i=0,1$ the issues to 40 in launches three and nine give

```math
2s+(n+3)x+y < 2-i\tau+\min(0,(x-y+\tau)/2)
```

with $n=1,2$ for the two priorities. Bound the minimum by its
second argument and multiply by three. Take $i=0$ for $\tau\le0$
and $i=1$ otherwise. Then

```math
3F-C+W=5s+10.5x+4.5y
< 6+(1.5-3i)\tau\le 6+\tau/2.
```

So $3F-C<3(1-t)$. In particular $F/C<1/3$ at $t=1$.
The same three-stop inequality gives $W-C<12/5$.
Since $W>107/20$, we have $C>59/20$ and hence $F/C<62/177$.
No transfer between purchases enters the proof.

## A phase test with no known frequency

Here is one conditional way to avoid a missed turn, adapting the
[continuous strength scan](../../openRSI/thermal/shells/TURN_SCAN.md).
In each pair call the durations $U,V$. Prepare the same balanced
two-level probe with fixed positive angular gap $\omega$ in the
local units. On each independent block draw one uniform strength
$r$ on $[0,1]$ for both intervals. Require the actual gap to scale
as $r\omega$. Choose one of two calibrated quadratures by a fair
coin. A signed outcome at duration $U$ has mean $\cos(r\omega U)$
or $\sin(r\omega U)$ respectively. Use the same axis and reference
for both intervals.

On two independent copies per interval, record $u_1,u_2$ and
$v_1,v_2$, conditionally independent given the setting and axis,
each taking values $\pm1$. Take $\sigma=1$ on cosine and $-1$
on sine. Form

```math
Z_-=(u_1-v_1)(u_2-v_2),\qquad
Z_+=(u_1-\sigma v_1)(u_2-\sigma v_2).
```

Averaging over the two quadratures gives one minus the cosine of
the phase difference or sum. Integrating over the strength gives

```math
M_\pm=\mathbb E Z_\pm=1-\operatorname{sinc}(\omega(U\pm V)),
\qquad \operatorname{sinc}(x)=\sin(x)/x,\quad \operatorname{sinc}(0)=1.
```

For $0<d=|U-V|/(U+V)<1$ we have $M_->d^2 M_+$.
Indeed $(1-\operatorname{sinc}(x))/x^2$ decreases strictly for $x>0$.
Its derivative has the sign of $3\sin x-x(2+\cos x)$. Up to $\pi$,
the opposite expression and its first two derivatives vanish at zero
and its third derivative is $x\sin x$. Beyond $\pi$, use $x>3$.

| Rule | Pair A | Pair B |
|---|---|---|
| Signed | $M_-=0$ | $M_->0.23 M_+$ |
| Marked | $M_->0.34 M_+$ | $M_-=0$ |

In A the marked value of $d$ is at least $57/97$.
In B the signed value exceeds $115/239$. At $t=1$ the two
multipliers can be raised to $9/25$ and $1/4$ respectively.
A common nonzero visibility multiplying the quadrature means
rescales both moments by its square.

Use joint error intervals. For $m$ independent blocks per pair,
each statistic is in $[-4,4]$. The probability that any of the four
averages misses its mean by more than $e$ is at most
$8\exp(-me^2/32)$ by the bounded-variable inequality. Include
systematic and preparation errors separately. A total variation
error $\delta$ in the strength law adds at most $2\delta$ to
each ideal mean since its conditional expectation after averaging
axes is in $[0,2]$. An unresolved $M_+$ can leave the relative
test inconclusive. A fixed grid can alias both phases. The equalities
for $M_-$ survive even then, but the positive lower bounds require
the continuous scan or a separate alias control.
