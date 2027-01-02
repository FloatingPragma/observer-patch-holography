# Which four readings would calibrate three observers?

**2a and 2b · level-indexed repair v0.1 · bounded Level 202.**
Four duration ratios at 4300 would predict the relative
lengths of **3,414 gaps** at 4300, 5170 and 4720 if step
durations depend only on which of three doors agree.
The records identify the trips. The four independent timing
measurements are missing. The final law remains open.

[Exact calculation](calibration.py) · [Three observers](TURNS.md)
· [The 21 releases](../../openwave/anchor_test/full_opening/exits/rhythm/second_choice/RELAY.md)
· [Chain and packet hashes](PRICES.md)

## What the worker compares

On each single release after joint clearance on opening 1477,
a worker remembers its first outgoing door f. Let p identify
the neighbour that pays it and q the neighbour it pays next.
The initial grant contributes no receipt. Count steps from
one receipt up to the next, including the first worker's
handling and payment and ending when the next worker receives.

Test the class of positive step durations that depend only
on the equality pattern of p, q and f. This means the same
price table at every worker across releases. It permits
different prices for arriving through f and leaving through f.
It excludes a dependence on orientation, location or further
history. There are exactly five patterns.

| Price | Condition |
|---|---|
| A | All three agree |
| B | p and q agree, f differs |
| C | p and f agree, q differs |
| D | q and f agree, p differs |
| E | All three differ |

A comparison of signed entries gives the five counts.
Their scalar product with the prices gives the proposed
duration in common units. A local ratio assumes one
constant gain at that observer over both intervals.

## One instrument at 4300

Within each of the 21 releases divide the duration from
new receipt three to four by that from two to three.
The denominator always has counts $(1,0,1,0,0)$.
Use it as unit, so $A+C=1$. The table gives four
numerator rows. Call the independent ratios a, b, c and d.

| Reading | Release | A | B | C | D | E |
|---|---:|---:|---:|---:|---:|---:|
| a | 3142 | 19 | 4 | 34 | 34 | 41 |
| b | 3321 | 48 | 13 | 87 | 87 | 109 |
| c | 3508 | 2 | 3 | 10 | 10 | 5 |
| d | 4093 | 14 | 5 | 27 | 27 | 23 |

With the denominator first the determinant is $-3040$.
Solve the five equations and require every price to be
positive. The archive gives 200 different rows for the
3,414 consecutive gaps on 520 releases. The replay expresses
every row in this basis and checks all five coefficients
of the reconstructed row exactly.

Four is the minimum number of ratios of this form. With
fewer, fixing the unit leaves a nonzero direction in the
kernel. At any positive solution a sufficiently small move
along that direction preserves positivity and all measured
ratios. At least one of the displayed rows must change.

## What would refute a common payment duration?

The [echo and split comparison](../../openwave/anchor_test/full_opening/exits/rhythm/second_choice/echoes/README.md)
allows different prices for opposite directions. With its
assumptions of a date per group and stationary directed
durations across treatments it predicts the same price per
payment on all these closed gaps. Its four predictions here
are **66, 172, 15 and 48**, respectively. Within the five
price class, agreement on just these four ratios forces all
five prices equal, since the solution is unique. A resolved
disagreement tests the timing assumptions even if every
echo reply still arrives in the expected group.

Here the denominator spans receipts two to three at 4300.
The longer denominator from one to three in the echo
comparison is a different measurement. We use only the
untouched chains for our counts. In particular we make no
assumption about how a charge for a turn would apply to
a group of several payments.

## Test at a different observer

Reserve the [ratio s at 4720](PRICES.md) on release 5873
outside the 21. Its numerator covers credits 332 to 333
and its denominator 333 to 335. The respective rows
are $(5,3,14,14,8)$ and $(11,3,15,15,18)$. Eliminating
the prices gives

$$
s=\frac{682a-295b+1104c+471d}{-2034a+755b-1728c+1613d}.
$$

The echo values give $22/31$. This checks the units.
No measured duration was used to select the table or either
side of the equation.

## Why these four?

We selected the releases after inspecting the paths.
Of the 5,985 four-element subsets, 4,167 have full rank.
Suppose each input ratio has absolute error at most
$\epsilon$. For a predicted gap in denominator units
write its value as a constant plus a linear combination
of the four inputs. Its error is at most $\epsilon$
times the sum of absolute coefficients. This bound
allows any signs of the four errors.

Minimize the largest such sum over the 3,414 individual
gaps. The selected four attain **$1053/190$**, the lowest
value among the full rank sets. The row $(12,3,29,29,21)$
attains that maximum. This comparison assumes the same
absolute precision on each ratio. It concerns individual
gaps. For s use the displayed numerator and denominator
separately, require a positive lower bound on the denominator
before dividing and compare with the independent reading.
If the intervals are disjoint, the joint assumptions fail.

Run `python -IBS calibration.py`. It checks both packet
priorities for the original selection, enumerates every
subset and verifies the prediction at 4720.
