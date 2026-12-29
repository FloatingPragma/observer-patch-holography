# What can change a neighbouring observer’s record?

**OPH-01 · Ordinary service on an admitted finite opening.** Fix the links, the first lane, each receiver’s priority and any supplied interventions at their specified cuts. Finite funding settles if every working register can reach a collector. Any permissible ordering of the independent senders and receivers gives the same immutable journals on this opening. Matching a debit to its reciprocal credit and ordering entries within each book therefore yields one acyclic order of original events. A smaller observer group can know fewer relations than a larger group. The proof index used to order writes supplies no elapsed time. [Settlement and schedule proofs](../../../paper/executable_observer_construction.tex#L430) · [Causal order on the service](../../../Lean/ObserverPatchHolography/PayRule/Contacts.lean#L721)

## A local change can influence a receiver only through contacts

During one half-service, each sender decides how many units to send, and where, from its own state. Its targets lie on the other lane. A receiver updates using only its previous local state and the packets issued or withheld by its neighbouring senders in that service. Direct clock reports between Ada and Bea use their endpoint data during their own transfer. The global count of payments controls when the implementation stops; no observer receives that count or a stopping message. An earlier-stopping run can be extended by empty services without changing any observer’s book. Collector totals and memory-allocation checks supply no later working input. Separately programmed laboratory decisions that consult another observer count as external inputs and must be included at the place where they enter. [Kernel](service.c#L33) · [Preparation and memory limits](RULE.md)

Take two successful runs with fixed service choices. Include a site's own previous state and every potential incoming sender as parents for that half-service, and keep the same localized external inputs on the cone being compared. If the two openings agree at every ancestor of a cut at Bea, her complete journal prefix at that cut agrees. Induct backwards one stage: the parent states determine each incoming slot, its contents and Bea's previous memory, so identical parents give the same update. This covers interventions that *suppress* a payment as well as those that add one. Changing an opening at graph distance greater than the number of elapsed service stages cannot affect that cut. For a fresh source bit on fixed traffic the bound is sharper: copying by union propagates the bit precisely along actual paid contacts and subsequent local records. On complete Level 3, observer 7 received the corresponding yes/no answers for all 32 source subsets, with a silent reporter as control. [Cone induction](LocalHistory.lean) · [Source records and controls](experiments/source_cone_geometry/README.md)

## Which shared page detects settlement?

The consensus hypothesis R3 asks for **settlement if and only if the observers agree** on the specified shared reading. Compare the payer's [budget for each working door](experiments/settlement_accounts/README.md) with the recipient's count. The total difference is the unspent surplus plus tickets still in flight. This proves R3 for those readings on ordinary causal cuts with a working neighbour at each station. The [integer descent](experiments/settlement_accounts/DESCENT.md) gives progress even when a unit moves without changing the total difference. An isolated payer has no working contact to check. General overlap agreement under refinement remains open.

Two other comparisons give different answers. On the default whole Level 0 opening, the first half-service already delivered 54 working tickets. Every working credit matched its debit, with the same original payload. Nineteen registers could still pay. The next half-service delivered another 54 working tickets. At settlement, all 3,070 working tickets matched. Reversing independent traversal gives the same counts. Thus agreement on delivered tickets can hold strictly before settlement. Conversely, on a settled whole Level 4 preparation, Ada and Bea kept different originals for one acknowledged pair. [Full requirement](../REQUIREMENTS.md#one-list-for-every-candidate) · [Page counterexample](experiments/cut_variance/echo_clock_marks/README.md)

To reproduce the nonempty Level 0 cut from the repository root:

```python
from model.candidate_laws.level_indexed_repair import Settlement, prepare
from model.candidate_laws.level_indexed_repair.verify import match_tickets

for reverse in (False, True):
    run = Settlement(prepare(0)).advance(1, reverse=reverse)
    match_tickets(run)
    assert int(run.credit.sum()) == 54 and (run.stock[:-1] > 1).sum() == 19
    run.advance(1, reverse=reverse)
    match_tickets(run)
    assert int(run.credit.sum()) == 108
    run.advance(reverse=reverse)
    match_tickets(run)
    assert run.settled and int(run.credit.sum()) == 3070
```
