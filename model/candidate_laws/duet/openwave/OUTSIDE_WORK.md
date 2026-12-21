# Counting ready answers after two cancellations

**One observer can recover the freely transferable work from ready
and wait answers alone.** Start with two pairs on L0 and one spare
unit. For 258 of 306 ordered placements, both pairs cancel almost
surely. On each such opening, observer 11's limiting ready fraction
identifies the two, four or six spare halves left over. It works
without matching a first contact, detecting the last release or
knowing the listener's final clock type.

[Calculation](outside_work.py) · [Receipt](outside_work.json) ·
[Accessibility](SECOND_MEETING.md) · [Direct payment counts](FINAL_WORK.md).
Run `python -B -m model.candidate_laws.duet.openwave.outside_work`
from the repository root. The frequencies are predictions of the
finite instrument. The direct payments use selected native records.

## 2a · What to read at 11

Start with vacancies at $0,C$, doubles at $1,D$ and singles elsewhere,
blank edges, and $C,D$ ordered distinct homes outside 0 and 1.
Give each of $C,D$ reserve 3.5 and all others 3. Use $e_4$ everywhere
for the payment comparison. The frequency proof works for every
opening hand and every distribution of the same spare unit.

Let $H$ be the eventual number of spendable halves. On **every**
local question, including waits, record one if 11 answers ready
and zero otherwise. Hide the other answers, prices and addresses.
Compare the sample mean against both columns on the right.
As a separate check, retain the outgoing local price $Q_{11}$ and
count the fraction above 3, once on questions and once on ready ticks.

| $H$ | Ordered openings | Above 3 per question | Above 3 per tick | Ready per question, T | Ready per question, D |
|---:|---:|---:|---:|---:|---:|
| 2 | 98 | .095238 | .092450 | .861270 | .973410 |
| 4 | 106 | .173913 | .168821 | .858631 | .970428 |
| 6 | 54 | .240000 | .232972 | .856008 | .967463 |

T and D are the two persistent [clock types](SECTORS.md) after
settlement. Every pair of entries in the last two columns differs
by at least .002623. A reading within .0013 of its limit separates
all six alternatives. A nearest-entry decision is eventually correct
almost surely. This is **not** a finite-time error estimate. Adjacent
questions are correlated. The remaining 48 openings cannot finish
both cancellations. The table gives no decision about those records.
[A second bit on 10–11](REMAINING_LISTENER.md) includes them.

In particular $(C,D)=(5,6)$ gives six halves and $(6,5)$ gives four.
The same energy at opening can give different late clocks. On the
other hand, at fixed $H$ and type many distinct sources give the very
same fraction. It identifies an amount within this family. It cannot
locate the original pair or determine how it moved.

## 1 · Which amounts are forced?

The [free threshold](SECOND_MEETING.md) puts both repairs within
reach exactly when $\rho\le3$ at this budget and proves almost-sure
completion there. The [stable cost enumeration](FINAL_WORK.md)
excludes every final cost above four at opening excess five. For
each of the 258 successful placements, the independent enumeration
through four gives just one **cost**, $1+\rho$, even where several
signed patterns remain. Thus $H=2(4-\rho)$. Face releases settle
almost surely and the subsequent reserve payments preserve $H$.

A finite one-sided test also works from the very first question for
the two specified orientations. Before any cancellation the available
halves number at most two. After one, the two surviving signs cost
two units and at least one edge unit is required by the cut identity.
That leaves at most four halves. After both, the edge cost is at least
$1+\rho$ even before stabilization. Thus a single $Q_{11}\ge5.5$
or five consecutive successful payments 12 to 11 on 11's questions
excludes $(6,5)$ throughout. The [payment proof](FINAL_WORK.md)
ensures eventual detection on $(5,6)$. A short run of failures
cannot establish the other orientation.

## 2a · Why one history gives the frequency

Within a settled pattern let $x_i=2Q_i-6$. The placement $x$ is a
weak composition of $H$ into twenty parts. The [stationary
weight](CIRCULATION.md#3--stationary-reciprocity-for-all-settled-hands)
is uniform over placements with a copy of $B=\exp(-\beta G)$ at each
home, restricted to its block, then normalized. A ready filter turns
$B$ into $\exp(-\beta Q)I$. A wait gives the remainder. Quiet turns
preserve the identity. Each payment's reverse has the same summed
price and the same weight. The checker verifies the local identities
through six halves including donors going empty.

Mark every question of 11. Each proposal has mark probability $11/80$.
A payment incident on 11 has a reverse incident on 11. Thus the
marked part $R$ of the full channel $C=R+S$ sends the weight to
$11/80$ times itself. The channel $K=R(I-S)^{-1}$ between successive
questions preserves the normalized weight. This sums over arbitrary
other activity. No proposal count enters the reading.

The only fixed adjoint effects within this pattern are scalars.
Indeed $K^*X=X$ is equivalent to $C^*X=X$. The [fixed observable
proof](TWO_CLOCKS.md#why-the-limit-is-unique-in-the-pattern) applies
unchanged at any finite $H$. The faithful weight forces
$X_y A=A X_x$ for every branch $A:x\to y$. On a reserve edge the
wait/wait and ready/wait branches stay at $x$ and are invertible.
Their quotient resolves the local scores. Removing those filters
from both-ready load branches exposes the quiet turns on every edge.
The [local commutant calculation](FREE_INVARIANTS.md#at-well-funded-ledgers-a-maximum-contains-entire-blocks)
forces a scalar on each fixed pattern. Invertible transfers connect
all placements, so the scalar is common.

For a bounded reading $Y_{n+1}$ at the next mark let $F$ be its
conditional mean effect and $m$ its stationary mean. Finite-dimensional
linear algebra now gives a bounded solution
$(I-K^*)L=F-mI$, since the stationary weight is the unique normalized
fixed weight. Write $L_n$ for the conditional expectation of this
effect after mark $n$. Then

$$
Y_{n+1}-m = L_n-L_{n+1}+\Delta_{n+1},\qquad
\mathbb E[\Delta_{n+1}\mid\text{past through }n]=0 .
$$

The first terms telescope. Bounded martingale differences have
vanishing sample average almost surely, for example by the exponential
tail bound and summability. This proves the limit on **one** record.
The finite prefix before stabilization drops out. Every subsequent
branch preserves the T and D blocks and fresh effects are block
diagonal. A mixture of patterns therefore gives a mixture of the
corresponding record laws. The possible limits above already include
both local types.

## 2b · Independent clocks, shared inference

The fraction of questions ending at $x_{11}=k$ and the corresponding
fraction of ready ticks are

$$
q_k=\frac{\binom{H-k+18}{18}}{\binom{H+19}{19}},\qquad
t_k=\frac{q_k e^{-\beta k/2}}{\sum_j q_j e^{-\beta j/2}} .
$$

The first is the composition count. For the second use the same
argument on the joint score of ready and final price and divide by
the ready fraction. Reverse payments replace the marked outflow at
each price. With $b=\sum_k q_k e^{-\beta k/2}$, the two ready
fractions are $3b e^{-3\beta}/(1+2e^{-\beta})$ and
$b e^{(\gamma-3)\beta}$. The [filter and clock calibration](PAID_DECAY.md)
supplies $\beta=1/16$ and $\gamma=(3+\sqrt5)/2$.

Every home can use its own clock and recover the same $H$ despite
different types. The twenty almost-sure statements hold jointly.
Neither simultaneous readings nor equal elapsed time are required.
The result concerns spare work in Duet. The conserved cost of a
stable edge pattern accounts for the missing part. A released
radiation mode and two or three resolved photons remain open.
