# Can the measured field steer the moving charge?

**The charge predicts an electric reading. The previous electric
reading does not predict which way the next allocation goes.**
The unforced Spindle rule makes the latter statement exact for
the ideal instrument, including when a moving charge is surrounded
by other loads. This limits using the individual discrepancy as
an ordinary freely responding charge.

[Plan](FORCE_PLAN.md) · [Scores](force.json) · [Reader](force.py)
· [Matched changes](spread.json) · [Checks](test_force.py)

## 1 · Read the next opportunity before disclosing the answer

Use the [four original Spindle settlements](REPLAY.md). Homes 0
and 1279 compare delivered contacts, in each origin's active
writes. At every meeting of a discrepancy with a single from
write two, use the preceding closing value $C$ on that same edge.
Give it positive sign for outward flux at the lower home. Forecast
motion if the product of the discrepancy's charge and the reading
oriented out of its present home is positive. Otherwise forecast a
hold. Abstain on zero. The displacement and force interpretation
is a hypothesis. The decision is a local transaction.

The [actual openings](../../unison_loom/law.py) at that appointment
are a common electric value plus two independent identically
distributed Gaussian errors. Their difference cancels the common
term. The assignment sign is conditionally fair given all
earlier decisions, entering loads and earlier electric readings.
Condition only on reaching the contact. Neither future survival
nor another move is required. This argument uses continuous
probabilities. The simulator checks for a comparison tie.

## 2a · What happened?

| Settlement | Correct forecasts | Offers | Fraction |
|---|---:|---:|---:|
| L3-1804 | 13,648 | 27,241 | 0.5010 |
| L3-2804 | 7,012 | 14,155 | 0.4954 |
| L3-3804 | 10,528 | 21,108 | 0.4988 |
| L3-41004 | 10,469 | 20,854 | 0.5020 |
| Combined | 41,657 | 83,358 | 0.4997 |

The combined simultaneous interval is 0.4918–0.5077. Restricting
to magnitudes above one detector standard deviation gives
15,072 of 30,042, or 0.5017, with interval 0.4887–0.5147.
Use the same [sequential bounds](kinetics/README.md) with 32
slots, 1% total error, and precision 1,000. The six groups
on each of five panels use 30 slots. At $n$ trials the half width
for the average conditional success probability is

$$
 \sqrt{2(n+1000)\log(3200\sqrt{1+n/1000})}/(2n).
$$

In the ideal model the bounds use fresh signs in a fixed
causal order, stopping at consent. The histories were already
studied. Treat the statistical comparisons as exploratory.
Using the negative of the current lower-minus-upper opening
difference reproduces every decision. That control uses the
answer itself. Conditioning on a future long track would
also change the question.

## 2b · Can a different reading of the same loads carry a localized disturbance?

Compare two histories with all future opening errors coupled
identically, including the same fixed transformations at any
other intervened contacts. Until the first stop, their common
electric readings may differ, but at each matched contact both
histories use the same winner. Mark the absolute differences in
the reported loads. For incoming pair totals $a,b$ in the two
histories the sum of the two outgoing absolute differences is
$|a-b|$. This is at most the incoming sum. Averaging either
output over a fresh fair choice gives $|a-b|/2$. The [local
identity](Transit.lean) uses both orders of rounding. This
argument does not require identifying a charge across collisions.

The [reader](spread.py) checks all 52 single-setting comparisons
in the 24 complete controlled [settlements](README.md). Twenty-nine
changes alter a transaction at launch. The sum of absolute
differences at the closes never exceeds two, and never increases
after launch. Twenty-two still differ at consent. Some differences
reach 31 neighbour steps on these finite histories. The comparisons
reuse arms and are not independent.

### A refinement constraint

This is a bound for the ideal probability law at a specified
localized perturbation. It extends the [isolated-walk argument](https://github.com/muellerberndt/universes/blob/72fd9ae93600cc847124c4ba0144879e26efce87/TRANSPORT.md)
to the changed **load reports**, through collisions. Fix the
intervention before future draws. Set the differences to zero
once either history stops, solely for bounding shared active
comparisons. The vector of expected absolute differences is
componentwise bounded by the sequence of pair averages applied
to the initial difference vector. The comparison holds at each
contact by conditional expectation and the nonnegative entries
of the averaging maps. It applies on any background, even after
the original track can no longer be named.

Let $N$ be the number of homes, $M$ the initial sum of absolute
differences, $\rho$ graph distance from their support and
$0<\eta\le1/10$. Weight the dominating vector by $\exp(\eta\rho)$.
In one contact the weighted projection on the pair has range
spanned by $(w_i,w_j)$ and kernel by $(w_i,-w_j)$. Their absolute
cosine is at most $\eta$. Write $y$ for weighted output and $b$
for weighted input minus output. The squared norm gain is at
most $-\|b\|^2/2+2\eta^2\|y_{\rm pair}\|^2$ by completing the
square. In one complete or partial sweep each coordinate enters
at most three pairs. Each post-contact value is its starting
value minus at most three changes. Thus the sum of squared
output pair norms is bounded by $6\|g_{\rm start}\|^2+
18\sum\|b\|^2$. The norm grows by at most $\exp(6\eta^2)$ per
sweep, since $36\eta^2-1/2<0$.

After at most $J$ sweeps including any partial ones, a specific
cut has probability at most

$$
 M\sqrt N\exp[-\min(r^2/(24J),r/20)]
$$

of any different load at distance at least $r$. Use the weighted
norm, Cauchy–Schwarz, integrality and
$\eta=\min(1/10,r/(12J))$. Multiply by at most $1+3NJ/2$ cuts
to cover all contacts. A pair word can see the other endpoint,
costing one extra edge. The local Lean identity does not formalize
this norm estimate.

On the supplied surface scaling with time per write proportional
to $2^{-L}$, bounded time gives $J=O(2^L)$. The planar subdivision
and radial projection away from the origin give edge angles
$O(2^{-L})$. Reaching a fixed positive angle needs
$r=\Omega(2^L)$. Since $N=20\cdot4^L$, the bound tends to zero.
A polynomial number of preassigned interventions is also covered.
On this clock a perturbation of the load alone cannot generate a
macroscopically propagating change in distant local load reports
with appreciable probability in the limit.

This conclusion excludes neither the link and electric response
nor a particle encoded jointly in several channels. It does not
cover propagation of a stop flag, journal copies, different service
orders between arms, a different scaling of time or a reconstructed
radial coordinate. It gives no exclusion for all repair laws.
