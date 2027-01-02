# How many energies does the reader need?

**2a · level-indexed repair v0.1 · bounded Level 202 opening 1486.**
Take the [payout sizes](README.md) at observer 23, grants 5150 and
5153, launches 1 through 1542, each priority separately. The table
gives exact minima **under the detector and price assumptions below**.
The final law remains open.

| Units at 10 | First six answers | Least occupied energies |
|---:|---|---:|
| 0 (O) | `112111` | 1027 |
| 1 (X) | `112131` | 5 |
| 2 (Y) | `121212` | 2 |

The complete record at 40 is the same in all three trials. A reader
using only that record cannot even decide which row applies.

[Proof checks](spectrum.py) · [Clock comparison](CONVERSION.md) ·
[Alternative using a mark](relay.py)

## What is assumed

Use independently stopped copies of one preparation within each row.
One time-independent Hamiltonian covers the apparatus, including any
memory, power and control used to produce the answer. At the specified
date apply the same passive measurement. The stop supplies no index,
history or answer. Require the size with certainty. The initial state
can differ between rows. The three instruments can be separate or
occupy separate blocks of one apparatus. No transition between blocks
is required. These are models of the answer sequences. No such
autonomous device has been found inside the repair service.

Date the stops by adding positive prices per signed peer entry at 23,
one table for all three rows. Use the same time units for evolution.
No transfer to 40 is required for the lower bounds. We exhibit prices
that also respect the directed payments to and from 40.

Purify a mixed state with an idle reference. Under autonomous evolution
each distinct occupied energy contributes one vector, regardless of
degeneracy. Therefore the rank of the Gram matrix of any orbit samples
bounds the number of such energies from below. Certain different
answers force orthogonality, even for a general measurement. An effect
for one answer acts as the identity on one vector and vanishes on the
other. Overlap depends only on the date difference. One unlike pair
consequently certifies a zero at every equal lag.

## Why O costs so much

Write $r=257$. The gap to launch two is $C$. Starting there, the signed
words between successive completions repeat $A,B,C,D,A,E$, truncated
at launch $6r$. Repeated letters mean identical words. Use the same
letters for their durations. As multisets $A+E=C+D$, so write
$L=A+E=C+D$ and $T=A+B+2L$. Set launch two to date zero.

| Name | Launch | Date | Answer |
|---|---:|---|---|
| $u_i$ | $2+6i$ | $iT$ | 1 at $i=0$, then 2 |
| $v_i$ | $3+6i$ | $iT+A$ | 2 |
| $w_i$ | $4+6i$ | $(i+1)T-2L$ | 1 |
| $z_i$ | $6+6i$ | $(i+1)T-L$ | 1 |
| $g_i$ | $7+6i$ | $(i+1)T-L+A$ | 2 |

Use $0\le i<r$, omitting the last $g$. Take all $v,w,g$, all $z$
except the last, and $u_0,u_1$. These are $4r$ vectors. To check pairs
without any timing fit, give each launch a vector counting how often
each of the six signed peers has occurred. Collect both orientations
of every difference between unlike answers. Compare each selected
pair's count difference with this set. [The finite check](spectrum.py)
uses an integer base larger than twice the total number of entries.
The leading differing coordinate dominates all lower ones. Thus the
check is exact for every price vector.

Only two disjoint pairs can escape. Their directed lags sum to a
known zero lag between different answers, meaning a lag of zero overlap.

```math
(w_{r-1}-u_0)+(u_1-g_0)
=(rT-2L)+(L-A)=z_{r-1}-v_0.
```

Follow the orbit first by one lag and then by the other. The end
vectors are orthogonal. The squared overlaps of the middle vector
with the ends therefore sum to at most one. Keep the pair with smaller
overlap and remove one member of the other pair. The Gram matrix is
the identity except for one pair with overlap at most $1/\sqrt2$.
Its rank is $4r-1=1027$. The same count check also runs on the five
[short purchases](../../openRSI/thermal/shells/LAUNCH_CLOCK.md).

**If only identical words have identical durations**, drop the multiset
identity. Use just $v,g,w$. The word differences give all the required
zeros, checked with one coordinate per distinct word. The sharp answer
is now $3r-1=770$. For attainment use that many cyclic slots, start
at zero, advance $r$ for each of $A,B$ and a whole turn for $C,D,E$.
Answer two on slots 1 through $2r-1$ and one elsewhere.

## The other two rows

In X the five vectors at launches two through six are orthogonal.
The equal-answer pairs $(2,4),(2,6),(4,6)$ have the same respective
lags as $(5,7),(3,7),(1,3)$, each with different answers.
In Y the first two answers already require two vectors.

## Positive prices attaining the bounds

For $M$ slots take equally weighted energies $k h_{\rm P}/M$ per
unit time for $0\le k<M$. At integer times the orbit visits orthogonal
Fourier rays in order. A fixed measurement groups slots by answer.
Set the ray at launch one to slot zero. Use the following residues
of the signed prices in the indicated order.

| Row | $M$ | $-40,-10,-38,+10,+38,+40$ | Slot answers starting at zero |
|---|---:|---|---|
| O | 1027 | 1, 1, 258, 1026, 1026, 769 | Two on slots 1 to 513, one elsewhere |
| X | 5 | 2, 1, 1, 5, 1, 4 | `12311` |
| Y | 2 | 1, 2, 2, 2, 2, 2 | `12` |

The moduli are pairwise coprime. The Chinese remainder theorem gives
one positive table, using the product for residue zero. The reader
checks every answer. To respect the [clock at 40](CONVERSION.md), take
a multiple $U$ of that product larger than the total basic cost of any
sample. Multiply dates at 40 by $2U$. Add $6(p+q)U$ to the cost of
each receipt from 40. Put the first launch at $(p-q-6(p+q))U$ relative
to the first receipt. This preserves all residues. The checks put
every completion before delivery and each return after the receipt
that prompts it, separately at both price choices.

**What changes with the carried mark?** On the [relay dates](README.md)
with the supplied reference of 121, the advances at 23 equal those at 40. Let $t$ be time since launch one.
The following slot assignments work with one reader per price.
Use shifts $(0,1,2)$ for O, X, Y at 20 and 19 and $(0,1,3)$ at 79 and
77. At the first price take $3t$ plus the shift modulo 54. At the
second take $t$ plus the shift modulo 72. [The check](relay.py)
finds no conflicting answer on any occupied slot across both priorities.
The initial shifts are supplied preparations. These are upper bounds.
With an identical initial ray and identical dates a fixed reader
cannot answer differently in O and Y at launch two.

## Finite errors in O

Suppose each answer errs with probability at most $10^{-8}$.
Can 1026 energies within a band of width $B>0$ carry at least 0.9999
of the spectral weight? Require the actual stops to differ from the
signed-price dates by at most $h_{\rm P}/(12000 B)$ each, after one
common origin shift. No frequency bound on the omitted weight is needed.

At actual unlike stops the measurement bounds the overlap by
$2\sqrt{10^{-8}}$ by splitting it with the effect for one answer
and its complement. Project onto the proposed energies and normalize.
The omitted overlap costs at most 0.0001. **Form the Gram matrix of
this projected orbit evaluated at nominal price dates.** For a measured
unlike pair move both dates to nominal values. After centring the
band, its overlap changes by at most $\pi B/h_{\rm P}$ times the lag
error. Every nominal witness therefore gives the same bound

```math
\delta=\frac{0.0002+0.0001}{0.9999}+\frac{2\pi}{12000}.
```

All subsequent equalities of lags, including the sum of the two
exceptions, are exact on this nominal orbit. Comparing two measured
lags directly would require four timing errors. Moving to nominal
dates cannot increase the dimension of the projected space.

The two end projectors now sum to an operator of norm at most
$1+\delta$. The retained pair has overlap at most
$\sqrt{(1+\delta)/2}<0.71$. Its Gram block has least eigenvalue
above 0.29. The other $k=1025$ vectors give a block bounded below by
$1-(k-1)\delta$ by row sums. The squared norm of the cross block is
at most $2k\delta^2$. The [rational check](spectrum.py) uses $\pi<22/7$
to verify

```math
0.29\,[1-(k-1)\delta]>2k\delta^2.
```

The whole matrix is positive definite, contradicting rank at most
1026. This excludes the stated concentration only at the specified
precision. It supplies neither a bandwidth measurement nor an
identification of the instrument with a particle.
