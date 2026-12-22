# Can the two hands supply the work?

**The answer is no for a difference of two fixed readings at this
contact.** This includes joint measurements of both hands and their
current loads. Retaining information across the contact opens a
different possibility.

[Plan](PAYMENT_PLAN.md) · [Paired readings](payment.json) ·
[Reader](payment.py) · [Finite algebra](Payment.lean) ·
[Checks](test_knot.py)

## 1 · The opposite traveller

Take the charged openings of the [current experiment](CROSS_PLAN.md).
At the second 2–3 contact the lower home reports word 22. In order,
the incoming loads are 0 and 2 and the outgoing loads 1 and 1.
The hand from 15 moves to 3. The other travelled from 8 to 3 and
goes via 2 to 9. Each origin uses $\pi/(6\ln3)$ per active write.

Reverse the doublet phase at 8 by π and repeat all 768 charged
runs from initialization with the same random draws. The laboratory
supplies this phase label. Every appointment, comparison word,
field reading, detector setting and active sign outside the second
read at 9 agrees within each pair. Each trial has its own seals.

## 2a · Observer 9 can see the change

| First gain at 2 | Plus at phase zero | Plus at phase π | Flips | Expected flips given the old signs |
|---|---:|---:|---:|---:|
| −1 | 141/384 | 166/384 | 25 | 20.67 ± 4.35 |
| +1 | 61/384 | 215/384 | 154 | 167.18 ± 8.98 |

The phase reversal raises both predicted plus probabilities.
With the same uniform detector draw an earlier minus flips with
probability $(p_\pi-p_0)/(1-p_0)$. An earlier plus stays plus.
The last column gives conditional means and standard deviations.
The [path calculation](../unison_relay/trace.py) applies because
the hand from 8 has no joint sign interaction. We also checked the
prediction by transporting its columns separately.

Take the change in plus frequency on reversing phase. Half the
difference of that change between positive and negative current
was 0.16797 ± 0.01402 against 0.19073 predicted. The planned
Hoeffding bound is $1.97\times10^{-5}$ for a fixed panel under
a nonpositive mean. The phase-zero signs existed when the follow-up
was planned. Use the conditional check above for the new runs.

After averaging phases equally, the half difference in plus
frequency between currents is −0.02018 ± 0.01519. The errors use
one observation per matched pair. The work contrast on those
same pairs remains 0.16582 ± 0.01042 with the calibrated meter
error. Reversals add no independent work samples.

## 2b · What any fixed pair of energy readings would predict

Suppose a reader assigns energy by a fixed measurement on the
two hands and their loads just before this contact. Allow a different
fixed measurement on the same two hands and updated loads just
after it. Ask whether the difference in the two mean readings can
account for the kinetic work assigned to this impulse at each
preparation. Exclude the field, previous records, source and phase
labels, other hands, detector and reset costs from those two inputs.
The readings can use the entire joint 25-dimensional hand space.

1. The [contact reader](payment.py) checks the paths, gains and
   transported columns in each delivery. The added full turn on
   3–4 leaves its pulse unchanged since its [generator](../chime/ports.py)
   has eigenvalues in $\{-1,0,1\}$. Other first pulse differences
   vanish. Both incoming hands have the same basis across polarities.
   At this crossing the change of the link acts as opposite scalar
   phases on the two travellers within each block. The incident
   and outgoing loads at this contact also agree between sources.
2. The hand from 15 has two orthogonal partner branches on the
   path to 12. With the partner unobserved, every local measurement
   averages equally over its triplet and doublet columns. A scalar
   phase on either column drops out. The hand from 8 has no partner.
   It arrives in an equal superposition of its two columns. The
   initial π reversal changes only the relative sign.
3. In each branch of the first hand, restrict any joint Hermitian
   reading to the two columns of the second. Write its diagonal
   entries as $a,d$ and its off-diagonal entry as $b+ic$.
   At relative phase $x+iy$ the mean is
   $(a+d)/2+bx-cy$. Averaging the two preparations removes both
   terms in $x,y$. Averaging the first hand's two branches
   gives one quarter of the sum of four diagonal entries, for
   either polarity. This holds separately before and after.
   A fixed auxiliary system independent of the preparation merely
   defines another such measurement.

Consequently the proposed difference has **zero** phase-averaged
polarity contrast. For the [source-first convention](../unison_loom/ACTION.md#work-and-stability)
the calibrated work is $W(m)=[(m+1)^2-m^2]/12$ at incident
central reading $m$ without noise. The two currents give $m_0+1$
and $m_0-1$ for a common background $m_0$. Their half difference
in work is exactly $1/6$. At least one of the four mean payments
must therefore miss by **at least 1/6** in these units.

[Lean](Payment.lean) checks the average, impulse contrast and
error implication under the stated hypotheses. The block and path
argument supplies the reduction. Numerical checks of the delivered
records test that argument on the implementations. The exact bound
uses the ideal algebra. It cannot follow from a tiny floating-point
residual alone for operators of unbounded norm.

## Which changes to the interaction would fail?

Keep these incoming hands, the phase pair, the load transition
and the work requirement. Allow **any unitary mixing of the four
occupied modes** at this crossing, even a different unitary for
each first gain. It must act on both phase choices in the same
way and send the occupied space to a common outgoing space.

In the two transported columns of each hand, the phase average
above gives the mean of every incoming measurement as its trace
divided by four. For any fixed outgoing reading, let $A$ be its
matrix restricted to the common outgoing space. A transfer with
matrix $U_q$ therefore predicts

$$
\tfrac14\operatorname{tr}(U_q^\dagger A U_q)
=\tfrac14\operatorname{tr}(A).
$$

The [trace identity](Payment.lean) holds independently of the
current. This rules out repairing this energy deficit by changing
an angle or even by adding an entangling gate within that space.
The result concerns the specified ensemble and energy comparison.
It does not exclude a law that changes the incoming preparation.

As a [sensitivity check](test_knot.py), replace one outgoing
column by an orthogonal direction outside the four. The projection
onto the original complement then rises from zero to one quarter.
This is a mathematical control. No such response has been
measured on Knot.

## What the exclusion leaves open

A retained bit makes a difference. Before crossing, the two phase
choices of the hand from 8 are orthogonal. A calibrated measurement
in that basis could store the choice without changing either input.
Correlating the stored choice with the sign at 9 would retain the
observed contrast. The two homes also know the first gain from their
records. Distinguishing the sources this way would supply information.
A physical payment requires an independent energy loss on the same
scale, including recording and reset. The field, a remote correlation,
the apparatus and the preparation remain possible contributors.
The exclusion covers one ordering of the impulse and leaves the
whole-step energy balance open.
