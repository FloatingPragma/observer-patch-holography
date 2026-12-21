# Does the direction of the first payment reach a second receiver?

**Yes, on an explicitly matched chain of payments.** When 0 pays
6, observer 15 receives the same half on 6's next ready tick with
probability 0.01183527. The same factor holds for 0, 4 and 7. It
is independent of the entire history through the first payment.
Looking only at 15's and 7's **own first questions** can give
the wrong sign. Including a wait followed by a receipt allows a
calibrated prediction from the terminals alone.

[Calculation](paid_relay.py) · [Receipt](paid_relay.json) ·
[First payment](paid_launch.py) · [Rule](../SPEC.md).
Run from the repository root with
`python -B -m model.candidate_laws.duet.openwave.paid_relay`.
These are model probabilities calculated over free histories.

## 2a · Two clocks and two ways to check the direction

All loads are single on L0. Every edge is blank. Give 0 the only
spare half over the floor of 3. Prepare its hand in the score-one
plane, 4 and 6 in the ground direction and everyone else in $e_4$.
Use the ordinary offer law. Compare the two signs of each launch
from the [first-payment calculation](paid_launch.py). One pair
matches the two mean clock counts at 0 through its first payment.
The other pair uses the opposite directions along $(2,-1,3)/\sqrt{14}$
in the supplied Bloch frame.

Write $\Delta$ for the probability on the positive launch less
that on the negative launch. Let $F_k$ be the event that 0's first payment
goes to $k$. Define $A_j$ for $(k,j)=(6,15)$ or $(4,7)$. It scores
one when $F_k$ occurs and the **first subsequent ready tick of
$k$** pays the half to $j$. Keep any intervening waits at $k$.
A different recipient, a nonpaying tick or an initial payment down
another route scores zero. For example 0 paying 1 contributes zero
to both counts. Count every opening.

| Plus against minus | $\Delta(F_6)-\Delta(F_4)$ | $\Delta(A_{15})-\Delta(A_7)$ |
|---|---:|---:|
| Matched means | $3.17589\times10^{-6}$ | $3.75875\times10^{-8}$ |
| Second direction | $3.57163\times10^{-7}$ | $4.22712\times10^{-9}$ |

The signed **reserve** in these two directions is half the signed
count, in model units. These are small differences. With a million
independent openings per sign the standard error of the
rightmost difference would be about $0.00012$,
since each $A_j$ has probability about $0.00375$ and they are
mutually exclusive.

### 1 · Why the same factor applies on both arms

All load comparisons are quiet. Every half transfer changes the
holder and preserves the unique excess. No other transfer can
happen between the arrival at $k$ and its next ready answer.
A wait at $k$ applies only its wait filter. Every other price
remains at the floor and the upper hand at $j$ keeps its ready
probability $d=e^{-\beta(3-\gamma)}$.

Conditional on touching $k$, the specific reserve direction
$k\to j$ has probability $t=(1/600)/(11/80)=2/165$. The chance
that $k$ answers ready depends on its price and hand alone, even
when another participant waits. Thus this same address probability
holds at the first ready tick. Equivalently at any score with
current ready probability $p$, sum $p(1-p)^r$ over all earlier
wait counts $r$. This gives one at each score, hence also for a
superposition under the diagonal filters. The first payment and
the tick occur almost surely because their chances per proposal
while pending are bounded below by positive constants. Therefore

$$
 \Pr(A_j)=td\,\Pr(F_k).
$$

One explanation uses only local readiness, the agreed turns before
the first payment and the subsequent location of the half. No
additional phase transported by the payment is needed.

### A check with the first two questions of the relay

For the same $F_k$, let $H_1$ record an onward payment to $j$ on
the next **question** of $k$. Let $H_2$ record a failed $k\to j$
reserve offer on that question and a successful offer of the
same direction on its next question. Keep all misses as zeros.
Conditional on arrival with ground or excited score the success
probability at that address is respectively

$$
u=d e^{-3.5\beta}=0.78456734,\qquad
v=d e^{-2.5\beta}=0.83516758 .
$$

For $x=u,v$ the two expected scores given arrival are $tx$ and
$t^2 x(1-x)$. No turn occurs on a reserve offer. The weighted
identity below holds on each score and therefore also for any
arriving mixture or coherent hand.

$$
\frac{(u+v-1)\Pr(H_1)/t+\Pr(H_2)/t^2}{uv}=\Pr(F_k).
$$

This check uses the two arrival weights from the first-payment
calculation. The arriving score is summed out. The observer never
has to know it. The [branch check](paid_relay.py) supplies local
settings solely to calibrate the instrument. It checks all four
first replies, the retry and a load wait with three basis hands
and a superposition. Reversing the arrow gives zero pay even
on two ready answers.

## 2a · Can the terminals do it without the relay records?

Use only the answers at 7 and 15, starting at the opening. Each
terminal $j$ records $Q_j=1$ if its **first** question pays it
from its designated neighbour $k$. It records $W_j=1$ if it
waits on its first question and its **second** question pays it
from $k$. Other outcomes score zero. No route, success or setting
is required ahead of either question.

| Launch pair | $\Delta Q_7$ | $\Delta Q_{15}$ | $\Delta W_7$ | $\Delta W_{15}$ |
|---|---:|---:|---:|---:|
| Matched means | −1060.410 | −663.959 | −71.455 | −43.485 |
| Second direction | −24609.808 | −24625.244 | −1660.158 | −1661.233 |

Entries are probability differences **multiplied by $10^{12}$**.
The plain difference of the first two columns, 15 minus 7, is
positive for the matched pair and negative for the second. The
first-payment difference is positive for both. A question at
a terminal can come before the first departure or after many
transfers.

Three local comparisons together can predict the initial directional
shift on these preparations. Calibrate the linear response of
$(Q_7,Q_{15},W_7)$ and $1_{F_6}-1_{F_4}$ using the three Pauli
pairs at 0. For any two source mixtures on the same plane,
probability differences are linear functions of the difference
of their Bloch vectors. The three terminal rows have numerical
singular values $(68048.6,286.49,2.424)\times10^{-12}$ for
antipodal differences. Solving that system gives

$$
 \Delta(F_6)-\Delta(F_4)
 \ \simeq\ -19554.15\,\Delta Q_7+7924.07\,\Delta Q_{15}
             +172112.75\,\Delta W_7 .
$$

It also predicts the unused $\Delta W_{15}$ from the same three
inputs with coefficients $(-0.070936,0.070547,1.005753)$.
The calculation uses unrounded values. This is a check of the
linear reconstruction on calculated probabilities. The calibration
uses the model's own first-payment response. It can amplify a
common absolute error bound on the three inputs by almost 200,000.
It gives neither a reliable per-opening estimate nor an independent
measurement of the source.

### Sum over all earlier routes

The [calculation](paid_relay.py) keeps the twenty possible holders
of the half and the joint triplet effects at 0, 4 and 6. An upper
doublet's own readiness depends only on price.
For each offer missing $j$, apply the passive filters at the current
prices. On a load replace the both-ready branch by the averaged
opposite turns. On an outgoing reserve offer by the holder, send the
both-ready branch to the other holder location. Keep every other
branch at the old location. Let $M$ be this backward sum with the
original proposal probabilities. Its mass is $1-r$ with $r=11/80$.

For the specific incoming reserve offer on $j$'s first question,
let $b$ be its effect in one draw. Only block $k$ contributes,
with $b_k=d\,P_k(3.5)/600$, where $P_k$ is the ready effect.
Let $L$ sum offers touching $j$ when $j$ waits. This is a sum of
passive filters multiplied by the weight $1-d$ of the wait. The
holder cannot be $j$ before either score. Then

$$
 X=(I-M)^{-1}b,\qquad Y=(I-M)^{-1}LX
$$

predict $Q_j,W_j$ respectively, evaluated in block 0 at the
opening. The first 256 terms of each series omit at most
$t(1-r)^{256}<10^{-18}$ for one series and at most twice this
for the composed score. That bounds truncation alone. The code
checks the fixed-point residual entrywise to $10^{-16}$. The rank
and probabilities of the terminal-only test are floating-point
results without an interval enclosure.

Remove the load turns while retaining every transfer and filter.
The two scores persist, about $7.82\times10^{-5}$ and
$3.61\times10^{-6}$ in probability, while the launch differences
vanish. In this control each home has a fixed score. A separate
twenty-location calculation with transfer probabilities
$e^{-\beta/2}p_h p_k/600$ for floor readiness values $p_h,p_k$
agrees to $10^{-16}$ on both arms.

## 2b · What the observers can agree on

The [matched events](HISTORIES.md) let 0, 4, 6, 7 and 15 compare
the first departure, the relay tick and the receipt. The terminal
scores use only their two personal question lists. The transfer
price is declared by the law. A decision on radiation would require
an independently identified field carrying energy and a prediction
of its transverse response and travel time. Local admission already
accounts for this signed payment. Neither the two contacts nor
their order gives a measured flight time.
