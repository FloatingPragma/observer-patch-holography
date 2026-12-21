# How much can a field steer the first move?

[Experiment](README.md) · [Rational check](bound.py) · [Bounds](bound.json)

At price 9, even the entire joint law of the first destination,
the number of questions at 0 and the number of ticks it records
through that move changes by less than $1.47\,10^{-7}$ in total
variation under field reversal. This covers arbitrary earlier waits
and movements of the reserve. The prediction excludes earlier seam
labels, the final bill and subsequent answers.

## The first moving offer

Take the [matched launch](README.md#one-identified-traveller) with
only one sign at 0 and prices 9 there and at 1, 4 and 6. Call these
four homes the star. The only nonzero signed links are on 0–1 and
0–6, with absolute value at most one. Until a move, each face has
absolute contrast at most two. No release occurs. A quiet turn or
an approved hold preserves the upper doublet of each hand. No new
single is measured. Thus, on every prefix before departure:

* Only a reserve transfer changes the prices, by half a unit each.
* The ready probability at $i$ is $p_i=\exp[(\gamma-n_i/2)/16]$,
  with $n_i=2Q_i$ and $\gamma=(3+\sqrt5)/2$.
* A ready pair on 0–1 can move for both field orientations when
  $n_0,n_1\ge9$. On 0–4 the minimum is 7 for both participants.
  On 0–6 the refund is always possible.

Departure occurs almost surely. Total price is bounded, so the
conditional probability of a successful 0→6 move on the next proposal
has a strictly positive lower bound throughout this interval.

For a reference experiment **stop** at the first both-ready load
setting that requests a move of the sign. Do not apply a possibly
unfunded move. The reference question and price process is invariant
under the threefold rotation about 0. Before departure the upper
answers ignore which ports were turned. The contact probabilities,
addressed payments and initial price pattern have the same symmetry.
Each reference destination gets exactly one third of the probability
of any specified pair of central clock counts. At fixed unequal current
prices the three exit chances generally differ.

Use identical proposals and ready uniforms for all three field openings
and the reference. They give the same destination and clock counts
unless funding fails before departure. Even with a different field
label in an earlier report the same coupling works for these selected
observables. One common exceptional event suffices for the pairwise
total variation bound.

## Probability of leaving the funded region

Stop the reference also if $n_0$ falls below 9 or rises to 27, $n_1$
falls below 9, or $n_4$ falls below 7. The ceiling on 0 simplifies the
proof. It imposes no cut on the recorded trials. The per-proposal
hazards of a move and a half-unit donation from a funded home $j$ are

$$
M=\frac{13}{1200}p_0(p_1+p_4+p_6),\qquad
D_j=\frac{2}{1200}p_j\sum_{i\sim j}p_i .
$$

Here the proposal count is only for summing probabilities. The time
readings are local. At a level $n_j=k$ suppose $D_j/M\le R$.
Until the level is first crossed downwards or the process stops,
sum the two hazards over **all** visits to the level, with the
probability of reaching each visit. This bounds the probability of
crossing by $R$ times that of moving from the level. The two events
are disjoint, so crossing costs at most $R/(1+R)$ in probability.
This argument allows excursions above the level and arbitrarily many
returns. Multiply the successive conditional bounds to reach a barrier.

At 0 the ratio $D_0/M=2/13$, and the incoming hazard is at most
$D_0$. Starting from 18 halves, the two barriers contribute at most
$(2/15)^{10}+(2/15)^9$.

For $j=1$ or 4, write $a,b$ for the half-unit prices of the other two
neighbours of 0. Then $a+b\le72-k-n_0$ since the other sixteen homes
are above or at their floors. Of the three neighbours of $j$, two
have ready probabilities no larger than at the floor. Comparing the
other two terms in $M$ to their geometric mean gives

$$
\frac{D_j}{M}\le\frac{2}{13}
\frac{1+2\exp[(n_0-6)/32]}
 {1+2\exp[(3k+n_0-72)/64]}.
$$

The numerator's logarithmic slope in $n_0$ is at least $1/48$ and
the denominator's is below $1/64$. Substitute 26 for $n_0$.
The [checker](bound.py) bounds the numerator exponential at $5/8$
by the cubic Taylor polynomial plus the fourth term times
$1/(1-(5/8)/5)$. It bounds the denominator exponential below by its
cubic using the positive fourth-order remainder. Everything through
the following comparison uses rational arithmetic.

| Barrier | Upper bound, rounded up |
|---|---:|
| 0 drops below 9 halves | $1.776\,10^{-9}$ |
| 0 reaches 27 halves | $1.332\,10^{-8}$ |
| 1 drops below 9 halves | $1.249\,10^{-7}$ |
| 4 drops below 7 halves | $6.843\,10^{-9}$ |

The sum before rounding is below $147/10^9$. This proves the bound
for the ideal law independently of the sample or its numerical precision.

## Could the direction test have seen a steering effect?

Change the probability of a move on a funded, both-ready odd offer
to $1/(1+\exp(C/16))$ for signed cost $C$, holding the questions,
filters and price accounting fixed. This is the [cost bias](BIAS.md)
used as a sensitivity control. The probability of hitting 1 first
is monotone as its bill falls from 3 to −1. Couple the two versions
until the first differing move. The cheaper arm can exit to 1 alone.
A hold leaves prices untouched and its turn stays in the upper
doublet. Other exits have the same chances while both are still
running. Thus there is no opposite contribution to cancel the following
event.

Take the first two proposals after release to be load questions
on 0–1 and then 0–6. On the first, require both ready and a coin
between the two move probabilities. The cheaper arm exits to 1.
On the second, the expensive arm goes back to 6. At the launch
prices $p_i>3/5$, the difference in the first coins exceeds
$17/33-16/35>1/20$ by $e^x\ge1+x$, and the second move has
probability at least one half given approval. Thus the direction
contrast exceeds

$$
\frac{26}{1200}\frac{13}{1200}\left(\frac35\right)^4
\frac1{20}=1.521\,10^{-6}.
$$

This conservative two-proposal bound alone exceeds ten times the
full native bound. The two processes can be distinguished in
principle by first directions. The sampled counts do not resolve
a difference this small. The separate approved-choice test uses
a more sensitive record.

At $q=3.5$ the star contains only four spare halves in total. A
three-unit move needs three spare halves **at each** of 0 and 1.
Nothing can add that missing reserve before the first move. The
refund orientation can move to 1 on the very first proposal. The
high-price conclusion therefore has a genuine boundary, even for
the unchanged law.
