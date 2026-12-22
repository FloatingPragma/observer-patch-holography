# Which bit can home 3 read?

**Home 3 answered 417 of 512 fresh questions correctly (81.45%).**
The question was chosen after the moves. With a single classical bit
as its only message and independent shared randomness, a receiver can
average at most 75%. Three classical symbols with shared randomness
reproduce all eight predicted answer probabilities.

[Archive](two_bits.json.gz) · [Generator and checks](two_bits.py) ·
[Earlier question at 5](../calorimeter/MEMORY.md) · [Hold controls](MATCHED_ORDER.md)

## 2a · A choice at the meeting

Use the [positive opening](ORDER_CLOCK.md) on blank L0. The double at
0 and vacancy at 2 start with upper rays $e_4$ like every single.
Homes 0, 1, 3 and 4 have reserve 3.5 and the others 3. Draw two fair
bits $x$. Hold at 0 with 1 for A and with 4 for B. Read in time order,

$$
W(a,b)=A^a B^b A^{12-a} B^{12-b}.
$$

Use $W(a,b)$ followed by AB, giving 13 holds per contact. Ask once
on face 0, pay a half from 1 to 2 and move 0→4 and 2→3. Then draw a
fair independent $y$. Use that setting for the 3–4 meeting. Repeat
each directed offer until approval except the one face question.
Keep every refusal and outcome. The address counts refer to approvals.
Elapsed ticks can vary. The detector at 3 guesses **one on tag 4**,
zero otherwise. Setting 0 asks for the left bit, setting 1 the right.

| Bits | $(a,b)$ | Predicted tag 4 at 0 | Correct at 0 | Predicted tag 4 at 1 | Correct at 1 |
|---|---|---:|---:|---:|---:|
| 00 | (8,6) | .07584 | 62/66 | .06075 | 65/74 |
| 01 | (3,9) | .16433 | 47/58 | .65068 | 38/58 |
| 10 | (9,8) | .74181 | 41/65 | .24727 | 38/51 |
| 11 | (9,2) | .91970 | 61/70 | .94496 | 65/70 |

Write $U_x$ for the product on $e_4$ in W, last turn on the left.
The appended AB and the move give $B^{-1}BAU_x$. The meeting adds
$A^{1-2y}$. Thus the probability of tag 4 is
$|\langle e_4|A^{2-2y}U_x|e_4\rangle|^2$. Both incoming signs are
upper. Wait filters, ready phases, work filters and the joint strict
sign act by scalars on the relevant upper blocks. The [turn proof](MATCHED_ORDER.md)
therefore applies to every retry history. The 192-bit check predicts
mean success .8386193145. The four settings were selected using model
probabilities before these draws.

## 1 · How much memory must cross the choice?

Let a classical encoder and decoder share randomness independent of
the fresh bits and question. Conditional on the coins and earlier
trials, each symbol prescribes two possible guesses. Two symbols give
at most two distinct pairs. At least two of the four inputs differ
from their assigned pair somewhere, costing at least two of eight
answers. This allows arbitrary processing on either side of the choice.
It excludes consulting the sender's history, a correlated timing
record or any other input about $x$ besides the message.

The fixed one-sided test at .01 gives the following upper tail at
the observed count, using the conditional success bound on each trial.

$$
\sum_{k=417}^{512}\binom{512}{k}3^k/4^{512}=0.0003180340\ldots
$$

The exact **probability table** requires three symbols in this class.
To see sufficiency, use shared coins to select one of nine tables in
the checker. For example, 0023 assigns the four inputs the answer
pairs 00, 00, 10, 11. Only the index among three pairs crosses the
choice. The interval linear solve certifies positive mixture weights
summing to one that give all eight probabilities. This control concerns
the binary guesses. The sample tests the one-bit bound.

The first 32 copies continued under the free lottery to the
[stopped clock decision](ORDER_CLOCK.md) at 3. Guessing one on a fast
decision gave 21 correct, with six slow calls. Their raw tags gave
26 correct. This secondary comparison has no separate rejection claim.

## 2a · A different test with no shared memory

The following are **calculated predictions**. Here the complete
classical information passing from the first stage to the second,
including any common random seed, must fit in $D$ symbols. Each stage
can use unlimited fresh randomness. Prepare one of 21 listed W words,
then independently select a second word to undo. For the second
word's parameters $(a,b)$ apply $B^b A^a B^{12-b} A^{12-a}$ in time
order. Each turn has twelfth power identity. These 24 holds implement
the inverse with positive holds only. Append AB and finish as before
at setting 1. All 50 holds are included in every preparation.

For first and second rays $v_x=U_xe_4,v_y=U_ye_4$, the tag miss at
3 has probability $1-|\langle v_y,v_x\rangle|^2$. A miss gives tag
0 or 3 with equal T and D weights for later passive observations.
Thus the slow sector T has half the miss probability. It vanishes
on a match. The minimum over 210 distinct pairs exceeds .05066762.

Two separate detectors work with every meeting tag hidden.

* Home 3 uses its [own prices and replies](ORDER_CLOCK.md).
* Home 12 uses the [full face-6 view](FAR_FACE.md) of the price at 8
  and the other four prices for 1,300,000 qualifying starts. The
  [recurrence proof](SETTLED_WORDS.md) ensures completion. Neither
  detector requires the sector assignments at 2 and 4.

Each has conditional error at most $\epsilon=1/4096$. These counts
at 12 are large. No remote sample is claimed. At either detector a
slow call has probability at most $\epsilon$ on a match and above
$.05065$ otherwise.

Let $p_{xd}$ be the symbol probabilities after the first word and
$q_{dy}$ the slow-call probabilities from each symbol and second
choice. A classical account in this class gives $\sum_d p_{xd}q_{dy}$.
With exact zeros on the diagonal and positive entries elsewhere,
the supports of the $p_x$ must be pairwise incomparable by inclusion.
Otherwise a matched zero would force an off-diagonal zero.

For the finite detector errors suppose six symbols suffice, padding
with unused symbols as needed. Set $S_x=\{d:2p_{xd}>q_{dx}\}$.
The diagonal bound gives

$$
\sum_{d\notin S_x}p_{xd}^2\le\epsilon/2,\qquad
\sum_{d\in S_x}q_{dx}^2\le 2\epsilon .
$$

Every $S_x$ is nonempty since $\sum p_{xd}^2\ge1/6$. If
$S_x\subseteq S_y$, split the off-diagonal probability over the
complement and $S_x$. Cauchy–Schwarz bounds it by
$\sqrt{5\epsilon/2}+\sqrt{2\epsilon}<.04681$. Hence these sets too
are incomparable. Each is an initial segment of a random permutation
with probability $1/\binom{6}{|S_x|}$, and at most one can occur.
This permits only 20 sets. The 21 choices force **at least seven
symbols** across this earlier cut.

### Arbitrarily many settings

Use powers of $W(6,6)$, filling unused slots with $A^{12}B^{12}$ to
match lengths. The two sixth powers are Pauli reflections along
the [upper axes](conjugate_check.py). The squared axis dot product
is $1/5$, so the product squared has determinant one and half-trace
$\cos\theta=2/5-1=-3/5$. Its axis is the cross product direction,
with squared vertical component $(3-\sqrt5)/8$. A mismatch of $k$
powers gives miss probability
$((5+\sqrt5)/8)\sin^2(k\theta)$. No nonzero integer $k$ makes it zero.
Otherwise $2\cos\theta$ would be a rational algebraic integer as the
sum of a root of unity and its inverse, yet it equals $-6/5$.
The same permutation argument limits any fixed $D$ to
$\binom D{\lfloor D/2\rfloor}$ settings. For each finite panel, the
positive minimum also allows the clock thresholds or face counts to
increase until the finite-error bound separates it. Precision and
observation time need not be uniform in the panel size.

### Why the restriction on shared coins matters

For Bloch vectors $a,b$ of the two rays, the T weight is
$(1-a\cdot b)/4$. Share a uniform unit vector $\lambda$. Send one
bit $s=\operatorname{sign}(a\cdot\lambda)$ and draw T with probability
$\max(0,-s\,b\cdot\lambda)$. This works since
$E|b\cdot\lambda|=1/2$ and $E[s\lambda]=a/2$. With tags hidden, the
upper hand's orientation at 3 is invisible after cancellation and
the T ray is fixed. The other hands' responses at fixed second choice
are independent of the first word because their hold counts are
fixed. The same T draw therefore suffices to generate the subsequent
passive law with the supplied response rules. A continuous classical
orientation can also implement the rotations directly. These tests
concern information retained through a specified comparison. They
identify neither spatial spin nor a propagation time.

## Reproduce

The archive contains 55,388 proposals. The reader checks the hash of
the decompressed list, all approved words, settings and ledger updates.
The seed is 202612220856 with separate streams per copy for the input,
question and law. Add the regeneration option to repeat the draws and
compare the complete list.

~~~sh
python -B -m model.candidate_laws.duet.openwave.radar.two_bits
python -B -m model.candidate_laws.duet.openwave.radar.two_bits --regenerate
~~~
