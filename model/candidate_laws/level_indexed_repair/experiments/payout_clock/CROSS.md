# Two receivers agree on every count but miss three reversals

**2a and 2b · level-indexed repair v0.1 · bounded Level 202 opening 1486.**
Observers 19 and 40 between them have both complete signed books
and the two series of carried counts. In two preparations those
inputs agree exactly. Yet **the order between the senders reverses
on all three comparisons**. Under stationary conversions no clock
rule on those inputs alone can date the sends in both preparations.
This includes nonlinear rules with arbitrary memory. The final law
remains open.

[Forecast](CROSS_PLAN.md) · [Native records](cross.json.gz) · [Independent checks](cross.py)

## What is identical?

Use the two [sequences](CROSS_PLAN.md) from first clearance on
command one, zero shift and route, thresholds 113 and 118. Each
gives 12, 14 and 12 units to interior workers in successive joint
grants. A separate payment recurrence selected these cases. The
native service reproduced the forecasts at both priorities and
both traversal orders. The recurrence agrees with all eight books
and both series of marks at every clearance.

Write $W_i$ for the individual issue from 8 to 19 with ordinal $i$
and $U_j$ for the issue from 23 to 40 with ordinal $j$. The earlier
[relay test](PATHS.md) used payout completions. Here both triggers
are **issues**, including when other payments follow in that payout.

Each receiver sees two receipts per grant. At 19 the six raw marks
of 40 are 121, 123, 123, 123, 126, 126. At 40 the marks of 19 are
120, 120, 123, 123, 123, 126. The two receivers can also compare
their signs, peers, issue ordinals and grant boundaries without
distinguishing A from B. The local books at 8 and 23 differ. This
test withholds those books from the proposed decoder, together with
other reports and the identity of the funded workers.

## Which interval takes the larger fraction?

Match each directed payment by occurrence and follow the local
posting orders. No edges across stations come from clearance.
The resulting paths give strict order.

| Preparation | Second issues | Fourth issues | Sixth issues |
|---|---|---|---|
| A | $U_2<W_2$ | $W_4<U_4$ | $U_6<W_6$ |
| B | $W_2<U_2$ | $U_4<W_4$ | $W_6<U_6$ |

Ask each sender to start a clock on issue two, read it on four and
stop on six. For each of $S=W,U$ measure

```math
r_S=\frac{S_4-S_2}{S_6-S_2}.
```

Assume positive affine conversions into common units over these
three stops, separately for each preparation, respecting the paths.
The stops lie in three purchases. The conversion must hold through
both intervening clearances. Independent resets remove the constraint.
In A the first interval on W lies strictly inside the first on U.
The second on U lies strictly inside the second on W. Therefore
$r_W<r_U$ in A and, by reversal, $r_W>r_U$ in B. Each fraction is
independent of origin and gain. This is a prediction for local
clocks with the stated stationary relation. Their measured intervals,
including errors, would have to resolve the inequalities to confirm
the signs independently.

The two receivers together must give the **same** fractions in both
preparations under any deterministic rule on the identical inputs.
This contradicts the paths. Even an arbitrary clock on each receiver's
book with a constant travel time back to its sender fails. Changing
one constant per link and preparation cannot change the fractions.
Extra information, varying delays or changing relative rates remain
possible. The argument does not require the two paths to have equal
transit times.

## Can the senders use their latest two counts directly?

This separate test was found on the [five earlier purchases](PATHS.md).
Write $X,Y$ for the latest counts of 19 and 40 known at an issue,
relative to the opening values 121 and 122. The reader obtains these
from signed paths and the initial marks. At each pair below **both
senders know the same $(X,Y)$**. Also $i-X=2$ and $j-Y=3$ throughout.

| $X$ | $Y$ | $i$ | $j$ | Path |
|---:|---:|---:|---:|---|
| 2 | 1 | 4 | 4 | $W_i<U_j$ |
| 14 | 10 | 16 | 13 | $W_i<U_j$ |
| 20 | 13 | 22 | 16 | $U_j<W_i$ |
| 41 | 25 | 43 | 28 | $W_i<U_j$ |

Allow each sender its own affine function of the two counts, even
a separate function per local difference between issue and confirmed
receipt counts. Allow independent constant conversions. On the table
their date difference must be a single affine function of $(X,Y)$.
It cannot have the required signs, since

```math
7(20,13)=(2,1)+4(14,10)+2(41,25).
```

The same argument covers prices on the sender's issue ordinal since
the differences are fixed. Thus neither the unequal reciprocal relay
nor the [last reply rule](PATHS.md#a-local-alternative-with-equal-weights)
can be applied at **both** senders with those endpoint inputs. Their
earlier three-station results stand. A grant-specific offset or
further local history would change the test.

## Can a reset between grants explain this failure?

The fourth pair above comes from the third purchase. The proof
requires fixed offsets through two clearances. For a test with no
such assumption use the [additional control](CROSS_PLAN.md#additional-control-on-the-two-sender-clocks).
Its [single grant](line.json.gz) pays 16 times at each end. At
issues 4, 13 and 16 the two senders again agree on the latest
counts with the same lags two and three. The pairs are $(2,1)$,
$(11,10)$ and $(14,13)$. W precedes U at the extremes. U precedes
W in the middle. Both priorities and both traversals agree. Since

$$
4(11,10)=(2,1)+3(14,13),
$$

no affine difference of dates on these inputs works even within
this purchase. A nonlinear rule need not preserve this average.
Run `python -IB acquire.py --line` to check the native record with
decompressed SHA-256
`41f6a57a1b52e46b5360b2c40ff9d8caa768cc08dd70bdb5045b2aa251c9691a`.

## What extra report suffices?

A receipt certifies the corresponding issue. An interior path can
also tell a sender about a distant issue **before** its receipt
count has returned. Keep the latest ordinals $I,J$ of W and U
known by signed paths, starting at zero. Include the current issue.
The ordered books suffice to reconstruct both ordinals after
comparison. The following alternative would carry the information
locally. It is an added readout on the books, with no change to
the service, grants or routing. The native run carried no such
extra tag.

Use the two paths from 8 through 21 and 38 to 23, and from 8 through
3 and 10 to 23. On a transfer along either path towards 23, send
$I-X$ with the existing count of 19. Towards 8 send $J-Y$ with the
count of 40. Update by taking maxima, crediting any newly learned
receipt as proof of the matching issue. The two extra bits below
are **per interior transfer**. They do not bound total memory.

* With no grants to 19 or 40 each returns one in three receipts.
  Its return reaches its sender before the next payout. At 8 the
  first such return follows issue two, at 23 issue one. Prior to a
  new return both begin with their own endpoint's mark at $-1$.
  Thus at the issuing station the difference is at most three.
  It is at least one at the watched issue.
* Elsewhere a learned issue arrives with the sender's corresponding
  receipt mark, so taking maxima preserves the upper bound three.
  Crediting the receipt gives the lower bound zero. Thus four symbols
  suffice in either direction.
* To reach the opposite sender a report must traverse one of the
  two paths. A detour revisiting a station cannot improve on what
  that station already retained from the earlier visit. Removing
  detours leaves a forward path, with local waiting allowed.
  Thus one direction per stream suffices at the two senders.

For an example of a shared ordering, assign $7(X+Y)$ at either
endpoint receipt, including the receipt itself. At a watched
issue assign

```math
7(X+Y)+(I-X)+(J-Y).
```

The added part is between one and six. If the sum of confirmed
counts grows, the order is strict. At unchanged sum both counts
are unchanged along a path. A later watched issue advances its
own ordinal, while a later endpoint receipt would have to increase
the sum. This proves strict order. The reader checks a local
message calculation in two traversal orders against full path
tracing on both preparations and the five earlier purchases.

| Preparation | $r_W$ in this convention | $r_U$ in this convention |
|---|---:|---:|
| A | $10/31$ | $8/21$ |
| B | $23/61$ | $10/31$ |

These numerical fractions depend on the ordering convention. The
**reversal** follows from the records and stationary conversion
alone. A proper clock still needs independent calibration.

## One direction also suffices

For ordering alone, keep just the forward reports from 8 towards
23. Write $S=X+Y$ and date an endpoint receipt by $16S$ as before
up to a change of unit. On either issue use

$$
16S+4(I-X)+
\begin{cases}
0 &\text{at W},\\
j-Y &\text{at U}_j.
\end{cases}
$$

Now 23 needs the latest W report and its own ordinal. At 8 the
local W ordinal suffices alongside the two marks. The remainder
above $16S$ lies between one and fifteen. At unchanged S each
new W increases I, outweighing even the largest final term three.
A subsequent U increases I or uses a larger final term. The reader
checks the order after dropping every reverse tag, including on the
single grant. These are two different conventions that preserve
the same endpoint intervals up to scale.

Run `python -IBS cross.py` here. With the native service repeat
`python -IB acquire.py --cross`. The SHA-256 after decompression is
`917f2c51fd2e70f3d8d89e55cdc2086fd063ec3fb2105cce6a4b714102d03eff`.
