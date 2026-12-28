# Which clock readings survive a change of source?

**Level-indexed repair v0.1.** Two groups of observers can agree on
how much crossed their boundaries. Two calibrated senders can still
get the order of the next arrivals wrong. One extra message per payment
settles the order on a fixed chart. Even with that message, two accounts
of the very same journals reverse which contact takes longer.
The final OPH repair law is open.

## 1 · What the observers keep

Use the [Collider opening and service](https://github.com/muellerberndt/large-defect-collider/tree/87b8d947ec9a925f1cfc03938951d7f7b4cc3b9a/docs/kernel/level-indexed).
Register numbers address hardware. The chart and receipt priorities
are supplied. A home holds two registers. Each tape entry records a
payment or a receipt, the door or sender slot and five label bits.
The [reader](books.py) pairs the nth payment with the nth receipt on
each working contact and checks the label. A loss to the collector
has only a paying end. Each register keeps one resident.

For the three whole spheres in R1, replay from the opening only. All
17 arrays of results agree with the archived values in each settlement.
There are 3,070 internal payments at Level 0 in either placement and
77,018 at Level 1. For fresh releases use Level 0, placement 12
(`neighbours`). Clear stock four, carry only the terminal hands and
start each further release with one resident per working register,
fresh labels, pages and counters. Add all grants before service.

## 2b · Two groups can count the same release

Take A to cover register 0 and its neighbours. B extends one more
contact. At each boundary count a debit to the exterior as +1 and a
credit from it as −1. A tick occurs when the sum reaches a new high,
starting at zero. The two groups share neither a home nor a counted contact.

| R1 | Readers at A | Readers at B | Ticks at A and B |
| --- | --- | --- | --- |
| Level 0, either placement | 3, 5, 11 | 6, 8, 12, 14, 16, 18 | 12 and 30 |
| Level 1 | 7, 9, 17 | 2, 4, 14, 22, 24, 32 | 12 and 30 |

The groups can each add their final signed totals. Why does that count
the ticks even if they disagree about which entry made a tick?

Preserve every local tape order and place each debit before its matching
receipt. The [checks](test_clock.py) reject cycles. At every register
the final debit count less the credit count, $G_i$, bounds every earlier
balance $Y_i$ from above. We check every prefix. On these preparations
this also follows from retaining the resident and finishing with one.

In any such joint history take any prefix. Write $X(C)$ for the signed
reading at boundary C. Every internal payment cancels except those
whose receipts are pending. Thus

$$
X(C)+N_{\rm pending}(C)=\sum_{i\in C}Y_i\leq\sum_{i\in C}G_i.
$$

At the end equality holds and nothing is pending. Every prefix of the
boundary list occurs at a joint prefix. These are the ceiling and final
value required by [overlapping_end](../../../../Lean/Geometry/CutReceiptClock.lean).
The [regional balance proof](../../../../Lean/ObserverPatchHolography/PayRule/RegionBalance.lean)
gives the cancellation on complete payments.

For the ring between A and B, its sum of local balances equals
$X(B)-X(A)$ plus pending payments within the ring and between the ring
and A in either direction. No edge skips the ring. If G is the final
ring balance, $X(B)\leq X(A)+G$. At tick $k+G$ of B, A has therefore
reached k. The contacts differ, so A reached k strictly earlier.

R1 has six ring registers with three surplus units each. With no ring
grant the prediction is equality. For 40 earlier histories under each
priority we change the exterior grants and hide the central amount
from the readers. The totals agree on all 80 releases. Move one unit
from 0 into the ring in each matched control. A loses one tick, B keeps
its count. The predicted offset uses the ring preparation.

### Can observers name the payment?

For this question use a stronger agreement. Identify each payment with
its receipt. Compare occupied service layers first, preserving local
orders within each. A service accepts credits then issues one to three
payments. Split an uninterrupted debit run after each triple. Credits
fix the issue layer one after the issuers of those credits. Without
intake use the first layer of the register's lane, even or odd, or two
after its preceding service. This reconstructs a logical order from
the books. No empty visit count enters the reader.

Each boundary has one sign per layer. Of m crossings there, a crossing
with u crossing predecessors and v crossing successors can occupy any
rank from $u+1$ to $m-v$. Place all predecessors first for the earliest
rank, all successors last for the latest. Interchanging adjacent
incomparable events connects the orders and changes rank by at most one.
The reader checks acyclicity and counts relatives along paths through
all payments, including those away from the boundary.

| R1 | Layers containing ticks at A and B | Ticks with a unique payment at A and B |
| --- | --- | --- |
| Level 0, either placement | 10 and 13 | 1 and 0 |
| Level 1 | 12 and 18 | 0 and 0 |

## 2b · Can a count of events measure the gap between two credits?

The [spacetime paper](../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex)
derives a fourth root of a count ratio for a regular population
approximating timelike diamonds. Test a particular choice of population
on the finite R1 books. This tests a proposed application of the theorem.
It leaves the limit theorem intact.

Use the pooled order of the [executable paper](../../../../paper/executable_observer_construction.tex).
Keep debit and credit distinct. From one tip to the next, count every
entry strictly after the first and strictly before the second along
the arrows. This open interval is the diamond. The [reader](diamonds.py)
uses all working journals. A lone register need not hold that history.

Take nine credits of a register, from its first through its last.
With L credits the selected zero-based ranks are the floors of
$j(L-1)/8$ for j from 0 to 8. Let N count the whole diamond and
$n_i$ count each of the eight parts. A clock measuring elapsed time
along this history must add. Even if it measures the greatest duration
between two tips, the whole must accommodate concatenation through the
intermediate tips. No equality of the eight durations is assumed.

With a common positive scale the exact test therefore requires

$$
T=N^{1/4} \geq S=\sum_i n_i^{1/4}.
$$

If the true durations may differ from the estimates by a fraction e of
each estimate, then $(1+e)T\geq(1-e)S$. The required error allowance
is at least $(S-T)/(S+T)$. The table rounds the lower bounds down.

| R1 reader | Whole count | Required allowance | Required weight ratio | Windows |
| --- | --- | --- | --- | --- |
| Level 0 Ada, 0 | 5,622 | 58.2% | 354 | 2,162 |
| Level 0 Bea, 11 | 5,716 | 59.1% | 433 | 2,025 |
| Level 1 Ada, 0 | 150,903 | 63.7% | 2,237 | 82,082 |
| Level 1 Bea, 7 | 151,376 | 63.7% | 2,301 | 83,232 |

Both Level 0 placements give the same numbers. For Level 1 Ada the
part counts are 16,631, 15,913, 15,024, 13,978, 13,076, 14,501,
16,366 and 17,429. The intervals are disjoint but need not cover the
whole. Giving the whole every entry of the settlement and each part
only its own register's intervening entries gives a weaker bound.
Even this requires at least 24.9% at every Level 0 register and 5%
at every Level 1 register. This bound needs only the local chain
and the total size, even if the remaining order changes.

**Can unequal positive event weights rescue the exact conversion?**
Use one weight per entry across all intervals. Scale the smallest
weight to one and call the largest K. After raising the concatenation
inequality to the fourth power, subtract the sum of part weights.
Only the entries of the whole outside the parts remain on the left.
The right contains only mixed terms with positive coefficients, so
replacing all weights there by one gives a lower bound. Thus

$$
K\left(N-\sum_i n_i\right) \geq S^4-\sum_i n_i.
$$

The ratio column is necessary with zero duration error. It makes
no claim that an assignment exists. Removing entries changes the test.

**Is the failure confined to long intervals?** For each reader the
last column counts all start credits and strides m with room for
two successive spans of m credits, for every $m\geq3$. Every split
violates the exact inequality, counting all events or counting only
credits in the same causal order. Some shorter spans escape this
test. The windows overlap and supply no independent trials.

To reproduce the scan, label each entry by its latest ancestral and
earliest descendant credit at the reader, including itself. The first
rank must be at least the lower tip's rank and the second at most
the upper tip's rank. Summing this table and removing the two tips
counts each open interval once. Integer square roots taken twice
bound each fourth root within a millionth. The calculation supplies
no absolute unit and makes no exclusion for a continuum limit or
a clock calibrated independently of the count.

### Would selecting a better subset fix the clock?

For one chain of tips there is an exact test. Allow a fixed nonnegative
weight per event, including zero to omit events. Keep the order and
the tips. For each event between the outer tips, find its last strictly
earlier tip p and first strictly later tip q. Call this its bracket.
An event belongs to interval $(i,j)$ exactly when $i\leq p<q\leq j$.
An intermediate tip itself has the two adjacent tips as its bracket.

Let $V(i,j)$ be the sum of weights inside the interval, zero for
$i\geq j$. Subtraction gives the total weight of bracket $(i,j)$.

$$
B(i,j)=V(i,j)-V(i+1,j)-V(i,j-1)+V(i+1,j-1).
$$

**An exact additive fourth-root clock on every pair of tips exists
with free event weights if and only if every bracket is occupied.**

Choose any strictly increasing readings t and absorb the common unit
into the weights. Set $V(i,j)=(t_j-t_i)^4$ for $i<j$. Adjacent
brackets require positive weight. For any longer span let x and z be
the first and last increments and y the intervening duration, possibly
zero. Then the required bracket weight is

$$
(x+y+z)^4-(x+y)^4-(y+z)^4+y^4 > 0.
$$

Only terms containing both x and z survive expansion. An empty bracket
therefore rules out every choice of readings. Conversely, split each
required weight equally among the events in its bracket. Summing over
the brackets inside any interval telescopes to the required value.
Thus on one chain with full support any readings fit. The construction
uses the target readings and has no predictive force. Independent
weights or additional clocks sharing the weights give further tests.

| R1 | Four credit numbers | Whole | First three | Last three | Middle pair | Outer bracket |
| --- | --- | --- | --- | --- | --- | --- |
| Level 0 Ada | 1, 33, 65, 98 | 5,622 | 3,462 | 3,595 | 1,435 | 0 |
| Level 0 Bea | 1, 32, 63, 95 | 5,716 | 3,615 | 3,695 | 1,594 | 0 |
| Level 1 Ada | 1, 193, 385, 578 | 150,903 | 98,707 | 95,410 | 43,214 | 0 |
| Level 1 Bea | 1, 194, 388, 582 | 151,376 | 99,375 | 95,787 | 43,786 | 0 |

At credits 1, 4, 7 and 10 all six brackets are occupied for each
reader. The tests reconstruct the six interval sums for dates
$(0,1,2,3)$ and $(0,1,3,7)$ with exact rational weights. At the wide
spacing even removing entries cannot fill an empty bracket. This
exclusion concerns **additive** time along the chosen chain. It does
not require the same weights across the two readers. Applying the
test to a different order or to new composite events requires fresh
counts.

## 2b · A third receipt reverses after two calibrations

Homes 7 and 15 send to home 14. Use ordinary priority. Add one unit
at each address in 5, 34, 36, 35, 15, 37, 31, 7, 31, counting both
occurrences of 31. Hide one further unit at 9 or 24. The local opening
at each participant is the same in both runs.

Give a proposed clock even the [merged records](crossing.py) of its
two registers, in delivery order, with a flag for events in the same
layer. Include the offered pages and frontier counts on receipt.
The public tapes are separate. The verifier reconstructs this stronger
interface using all the tapes. The clock sees only its local prefix.

| Contact | First send and receipt | Second send and receipt | Third send | Third receipt with 9 | Third receipt with 24 |
| --- | --- | --- | --- | --- | --- |
| 15 to 28 | 3 and 7 | 13 and 15 | 23 | 19 | 21 |
| 31 to 28 | 3 and 3 | 11 and 9 | 20 | 21 | 19 |

Positions start at one. The first 30, 24 and 18 entries agree at
homes 7, 15 and 14 respectively. Entry 20 at home 14 is a debit at
28 separating the receipts.

Require equal local prefixes to give equal readings. Require distinct
readings at the two calibration sends and strictly increasing readings
across the separated late receipts. Suppose that in each run, on each
directed contact, receiver reading is an affine function of sender
reading. This includes separate positive clock rates and origins and
a constant delay per direction, all allowed to change between runs.

The two calibration pairs on each contact fix the same affine function
in both runs. The third sends have identical prefixes too. Both third
receipt readings must then repeat, contradicting their strict reversal.
This finite counterexample leaves buffering, variable delays, nonlinear
conversions and independent local activity during silence open.

## 1 and 2b · What one extra message buys

The [relay](phase.py) is a proposed change to memory. Use the actual
settled payments. Only the added marks are calculated. A register
receives a mark on intake and passes on its own mark on payment. For
the proof write the logical layer as $2v+\ell$ with lane $\ell$ zero
or one. The relay recovers v at each occupied service.

* On intake from the other lane, add one to the received value if
  the receiver is even. Otherwise keep it. All intakes before the
  next debit agree.
* With no intake start at zero or advance by one after three debits.
  A partial batch exhausts the surplus and needs intake to restart.

Induction along the paid dependencies gives the claim, even after
silence. No update occurs in an empty service. For issuers in one
lane, compare their values, breaking ties by the known priority.

Capping at 18 gives third marks 10 and 11, then 11 and 10. Abstain
when both reach the cap. Across 384 changes of prior history and
grants per priority, 341 third orders agree with register 28, including
16 ties in service. In 22 cases a payment is absent, in 21 both marks
reach the cap. At the seventh payment 383 lack a pair and one reaches
both caps. There are zero answers there. Adding three units at 31 to
the nine grants gives 12 and 2. Interpreting residues by the shorter
way around a cycle of 19 reverses this comparison.

### A finite message for arbitrarily many initial grants

Send v modulo M and retain a local count. Read the first residue
after the lane adjustment directly. For a later service take the
smallest strictly larger value with that residue. This works when
the first v is below M and every step is at most M.

Fix a register i. Let D be its greatest working distance in its
component and $B=\sum_j(3^{d(i,j)}-1)$ over that component. Use the
maximum $B+D+2$ over i. To prove sufficiency, take successive occupied
issue layers l and h at i, with $l=-1$ before its first issue.

At distance d count debits from $l+1$ through $h-1-d$. At i there
are none. Every third debit goes to a fixed nearer neighbour, whose
next service falls in its own counting window. It pays at least as
many units as it has just received, since there are at most three
arrivals and it keeps a resident. Thus a bound N at that neighbour
gives $3N+2$ here, hence $3^d-1$ by induction.

Through $h-1-D$ the common window contains at most B payments. Two
consecutive empty layers in this component would stop it for good
without later grants. Hence the window has at most $2B+1$ layers,
so $h-l\leq 2B+D+2$. This gives both required bounds. The message
is finite. The accumulated private count can grow.

The Level 0 chart gives M = 5,494, which fits in 13 bits. With 8,192
grants at 0 every register wraps under each priority. Merging sender
readings by value and priority recovers every receiver's credit order.
Using two residues with the same decoder fails on stock four.

### Which contact takes longer?

Two assignments of dates fit the very same marked entries. For the
ordinary crossing use $9(38h+i)+3k$ for issue k at register i in
logical layer h, with k starting at zero. Add one or two for receipt.
Even the latest receipt precedes the next issue. Give the 15 to 28
link delay one and the 31 to 28 link delay two, symmetrically. Swap
them and keep all other delays at one. Every merged home order survives
both assignments. These hypothetical dates need information outside
the original private prefixes. They illustrate the ambiguity left by
the extra message.

## 2a · Does a prepared phase give a duration?

The R22 interior receipt gives 21 prepared cases on Levels 4, 5 and
the bounded Level 202 patch. With receiver symbols r and s at 19 and
20, and remote symbols a and b at 13 and 14, both expressions recover
all 252 receiver symbols at positions $21+k$ for $0\leq k<12$.

$$
r+(k+2)(s-r)\equiv a+1+k(b-a)\pmod 3.
$$

This is a retrospective check of the archived strings. At Level 5
the ordinary positive shift-one case and the exterior control agree
through the 33 recorded receiver symbols. The totals are 214 and
4,272 credits. Neither the early phase nor the agreement on order
determines a duration. A test of proper time needs an independent
reading that separates travel from waiting.

## Replay

Run `python -B -m pytest -q -W error model/evaluation/level_indexed/clocks`.
[Saved tapes](books.jsonl) cover the opening and both crossing arms.
The [full replay](replay.mjs) uses the [three pinned files](../README.md#replay)
in OPH_LEVEL_REPLAY. It reproduces the saved bytes and runs the controls.

For R1 set OPH_PAID_RELEASE to a directory with the [manifest](https://dovybzrnzxfo1.cloudfront.net/local-replays/level-indexed-repair/20261227-lir-v1/manifest.json)
as manifest.json and the history files for LIR-01-WHOLE-L0,
LIR-01-WHOLE-L0-PLACEMENT-12 and LIR-01-WHOLE-L1, using the listed
file names. The manifest SHA-256 is
`a4ae94857c9b84c7984e102e87211edbaf9623ba19a99882e519f11a3ecf3ca1`.
For R22 set OPH_TIMING_RECEIPT to the LIR-01-TIMING-PHASE zip in
that release. The tests verify file hashes before reading the records.
