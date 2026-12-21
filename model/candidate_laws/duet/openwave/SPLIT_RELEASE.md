# Can two outside observers confirm one split release?

**Yes.** After either sign of the face 0 release, two different
outside homes can each receive half of the unit and then compare
both balances on one shared question. Conditional on a release,
the probability of this combined reading exceeds
$1.52\times10^{-8}$ for every payee. This conservative bound counts
only short continuations in the ordinary free lottery.

[Calculation](split_release.py) · [Receipt](split_release.json) ·
[Release conditions](REPEATED_RELEASE.md) · [Duet](../SPEC.md).
Run `python -B -m model.candidate_laws.duet.openwave.split_release`
from the repository root.

## 2a · What counts as two receipts?

Use L0 with vacancies at 0 and 3, doubles at 1 and 10, blank edges
and one spare unit at opening. Start at a specified occurrence of
the release, selected without looking ahead. Face 0 has signed
contrast $+3$ or $-3$. Its five participants see their incoming
reserves at 3 and one payee rise to 4. The release comparison
above supplies the stronger premise that **all twenty** reserves
were at 3 immediately before this event.

For example let the payee be 0. Match these shared records.

* The next two questions at 0 are payments to 6 and to 4, in either
  order. Its reserve drops first to 3.5 and then to 3.
* The next two questions at 4 are the payment from 0 and a payment
  to 7. Its reserve goes from 3 to 3.5 and back to 3.
* Both 6 and 7 record a rise from 3 to 3.5 on their respective
  contacts. Count a miss if either already has a surplus.

Each of the three payments requires both participants ready.
The question counts include waits, so an intervening wait at 0
or 4 in its specified list breaks the match. No other contribution
can enter either list. These records account for the full unit
without assigning permanent identities to its two halves.

## 2b · A shared check of retention

Require the very next question at 6 after receipt and the very
next at 7 after receipt to be the **same** face 11 comparison
$(0,4,6,7,16)$. Each checks both incoming reserve labels, requiring
3.5 at each outside home. Keep every face setting and reply,
including waits. This establishes retention through that question's
incoming report. It sets no condition on later payments or on
whether the face releases again. The two delivery events need
no common timestamp.

The test allows either neighbour of the payee on the original
ring to relay one half. The [route table](split_release.json)
lists payee, relay, direct recipient, relayed recipient and
shared face for all ten choices. Each pair of recipients lies
outside face 0. Once they check the matching keys and the price
changes they can distinguish this history from one half passed
successively through two homes.

## 1 · Probability and controls

For the bound restrict to cases where the next three proposals
touching any of the four named homes are the three required
payments. Unrelated proposals still occur. This restriction is
only used in the proof. The records above are sufficient to
score a hit.

A proposal touches the four with probability $7/20$. Each directed
reserve setting has probability $1/600$, hence conditional weight
$1/210$. Each endpoint at price $Q$ answers ready with probability
at least $e^{-Q/16}$ on every history. The prices sum to 7 on the
first transfer and 6.5 on each remaining transfer. Each relay
allows three orders, since its receipt must precede its payment.
The two relay choices give six disjoint lottery orders even where
a pair of disjoint contacts has no order in the shared records.
The probability of two deliveries alone is therefore at least

$$
 6(1/210)^3 e^{-20/16}>1.856\times10^{-7}.
$$

The next proposal touching either recipient is the common face with
probability $(1/48)/(61/240)=5/61$. Multiplying gives the stated
bound for two retained payments. No extra factor for a particular
payee is needed because the same bound holds for each of the five.
Other continuations count as zero in this lower bound.

The executable checks all 60 short orders on reachable releases of
both signs. For these examples the opening spare halves are at 3
and 4 and the hands start in $e_4$. It verifies the common report
even with all five waiting. A return payment by the direct recipient
before the check preserves both earlier receipts but breaks retention.
In a separate one-half budget control prepared at the payee, the
second outgoing payment fails after the first succeeds.

These are calculated probabilities and branch checks. A classical
transfer of reserve accounts for both payments. No radiation,
particle identity, momentum or propagation speed follows from them.
