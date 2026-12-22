# Can a disappearing pair serve as an energy reference?

**2a · Two tests of equilibrium from delivered words.** At fixed
temperature a ratio of equilibrium populations can measure an energy
difference in thermal units if the degeneracies are known. Applying
that reasoning to an opening count and a subsequent repair requires
a common equilibrium. Test that assumption before assigning an
energy to a vacancy or a double load.

[Calculation](pair_inventory.py) · [Enumeration and controls](test_pair_inventory.py)
· [Unison Arc readings](round_screen/spectra/identification/INVENTORY.md)
· [Unison Loom readings](../../candidate_laws/unison_loom/INVENTORY.md)

## 1 · What survives contact?

Use each law's verified inbox and match the opposite words once.
Count loads zero, one and two. The net excess Q of doubles over
vacancies is conserved. The number J of removable pairs is the
smaller of the vacancy and double counts. A transfer on an odd total
exchanges the two loads. Equal loads remain equal. The only other
possibility is that 02 or 20 becomes 11, reducing J by one.
These statements follow directly from the sum and the bound of
one on the outgoing difference. They hold for every comparator
outcome. Settlement stops active comparisons at the first write
with J zero. Each home has three appointments per write.

Thus the repair itself has no stationary distribution with
persistent loss of pairs. Stationarity would keep the expectation
of J fixed, while every loss reduces it and nothing increases it.
There are still two questions observers can ask of the finite
sample. Could an equilibrium process give an opening and a stop
like these? Could contact with a reservoir at a fixed price explain
the direction of repair even from a transient preparation?

## 2a · Opening count versus first visit

At fixed \(q=|Q|\) and n homes, the number of assignments with j
pairs is
\[
 C_j=\frac{n!}{j!(j+q)!(n-q-2j)!},\qquad 0\le j\le (n-q)/2 .
\]
An independent identical distribution of loads with weights
\(p_0,p_1,p_2\) gives \(W_j\propto C_j R^{-j}\), where
\(R=p_1^2/(p_0p_2)\). A chemical potential for Q cancels.
The preparation weights 1,5,1 give R equal to 25.
A different fixed additive energy gives some other R.

Allow any process whose unrestricted marginal at each integer
write, including the opening, is the same \(P_j\propto C_j a_j\).
Require positive coefficients with \(a_{j+1}^2\ge a_ja_{j+2}\).
This includes a convex cost in pair number. Temporal dependence,
waiting and the order of visits can be arbitrary. The comparison
observes only the prefix through first hitting zero. It requires
the marginal of the underlying process before stopping, or the
same upper bound on the chance of a first hit at each label.

Condition on an active opening. Write k for its pair count and
t for the first hit. The probability of a hit by t is at most
\(tP_0/(1-P_0)\) by the union bound. The upper opening tail is
\(\sum_{j\ge k}P_j/(1-P_0)\). Twice the smaller of these bounds,
capped at one, is a conservative p-value for that P. This follows
by applying a union bound to the two one-sided tests.

For any positive R compare normalized P with W above.

* When \(P_0\le W_0\), use W for the first-hit bound.
* Otherwise \(P_j/W_j\) is log-concave and starts above one.
  On conditioning both laws on activity the ratio is multiplied
  by \((1-W_0)/(1-P_0)>1\). Extend that multiplier to j zero
  for the crossing argument. The indices where the ratio is at
  least one form an initial segment. Equal active totals then
  imply that every conditional upper tail of P is at most W's.

Consequently
\[
 \min\left(1,\frac{2\max(t W_0,\sum_{j\ge k}W_j)}{1-W_0}\right)
\]
bounds the p-value for every member of the class. The inequality
holds pointwise for every split R. The reader chooses a tight
integer split by bisection and sums unnormalized integer weights.
The split is a calculation aid. It estimates no physical price.
The separate fixed-preparation test uses just the first-hit bound.

The shape assumption matters. For example, take a uniformly
random starting point on a periodic list with alternating counts
zero and k. Every active start then has that large count and hits
zero on the next visit. This is a stationary count process outside
the class. It makes no claim to implement local repair.

## 2a · A reservoir at each contact

Now allow **any opening**. At a given seam write a, b and s for
the probabilities to end at 11 from 02, 20 and 11. Condition on
the observed past, seam and incoming loads before each comparison.
Allow different fixed probabilities on every seam. Require
conservation of the total and stationarity of weights
\((e^v,R,e^{-v})\) in the order 02, 11, 20. The signed bias v
can vary by seam. Balance of the middle weight alone requires
\[
 R(1-s)=e^v a+e^{-v}b .
\]
No detailed balance or global equilibrium is required here.
A heat bath redrawing the three states in proportion to these
weights gives an example. Mixing this rule with holding also works.

Predict 11 whenever the incoming total is two. On a correct
prediction multiply by the reciprocal of its probability under
the proposed kernel. On a miss set the score to zero permanently.
Other inputs have factor one. For each fixed kernel this is a
nonnegative test with conditional mean at most one per factor.
A predicted event of zero probability is already an exclusion if
observed. The probability of ever reaching log score seven is at
most \(e^{-7}\), including at settlement. One may truncate at any
finite number of comparisons and then take the increasing union.
Every incoming total of two counts, including the holds.

Let h count 11 holds on one seam. Each observed loss direction
costs at least once its negative log probability. Holds cost at
least \(h(1-s)\). With zero bias, each observed direction of
probability u therefore costs at least
\[
 -\log u+hu/R\ \ge\
 \begin{cases}
 h/R & h\le R,\\
 1+\log(h/R) & h>R .
 \end{cases}
\]
Minimize over \(0<u\le1\) to obtain the bound. With unrestricted
bias keep only seams with both directions observed. Use
\(e^v a+e^{-v}b\ge2\sqrt{ab}\) and charge twice the same bound
at \(u=\sqrt{ab}\). One direction alone loses this constraint.
For \(x\ge1\), \(\log x\ge2(x-1)/(x+1)\) by differentiation.
The reader uses this smaller rational bound and rounds down to
millionths of a log unit. The bound is nonincreasing in R, so
a single score excludes all lower ratios at the same threshold.
A zero in the reported integer range means no exclusion at one.

Both tests describe familiar records. Their nominal error bounds
assume the stated sampling laws, including counting unsuccessful
or unfinished trials if any were booked. Selecting only successful
stops would invalidate the comparison. Neither test assumes the
actual repair was drawn from those equilibrium alternatives.
Neither yields an absolute mass. A reservoir whose bias or kernel
adapts to the incoming field can evade the second test.
