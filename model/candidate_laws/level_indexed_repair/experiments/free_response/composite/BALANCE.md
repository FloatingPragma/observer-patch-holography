# Who supplied a joint arrival?

**The two receipts and the prefixes of their payers' books determine
the two funding sites, counting repeats.** Follow the payments back
through earlier receipts as far as necessary. This works even when
the two grants come at different times. There is no assignment of
one particular grant to one particular receipt.

These are results for level-indexed repair v0.1. The final law
remains open. A credit in this argument counts a receipt. The
calibrated price counts modulo three.

## 2b · A finite implication

Start at a known settled opening with zero or one unit at each
working register. At most two further units may be granted, neither
to D. D records two receipts before making any issue. Give the
observers access to comparisons of the matching entries. Begin at
D and request the following records.

1. For each receipt ask its payer for the prefix through the
   corresponding issue. Match successive uses of the same directed
   contact in order, counted from the opening.
2. Repeat for the receipts in those prefixes, extending a prefix
   only if a later entry is needed. Stop when every receipt has
   its matching issue. This terminates on finite books because
   each request follows a predecessor. The reader never needs
   a message announcing that the whole sphere has settled.

In the resulting prefixes write \(o_i\) for the number of issues
and \(r_i\) for the number of receipts at \(i\). D has two receipts
and no issues. Every receipt has a different matched issue, so
\(\sum_i o_i\ge\sum_i r_i\). A payer has at most one unit initially
and keeps its last unit. Thus \(o_i-r_i\le g_i\) where \(g_i\)
counts all grants to \(i\), even grants outside the prefixes.
Unvisited sites have both counts zero. Therefore

\[
2\ \le\ \sum_{i\ne D}(o_i-r_i)\
   \le\ \sum_{i\ne D}g_i\ \le\ 2.
\]

Every inequality is tight. No issue in these prefixes lacks a
receipt. At **each** site other than D, \(o_i-r_i=g_i\). The
observers can read off the two funding sites and, on any agreed
price table \(q\), predict their total price by summing
\(q_i(o_i-r_i)\) away from D. The proof uses no elapsed duration,
detector fit, fixed path length, source mark or individual task
identity. The same inequalities hold for a budget of \(k\) units
when D records \(k\) receipts before issuing.

### Which facts have to be supplied?

The two-unit ceiling and the settled opening matter. With an
unreported extra unit, an additional grant to a distant signed
site after the two receipts preserves all these prefixes and
changes the programme's total price. With an initially payable
unit, the bound at that payer can already fail. Neither counterexample
requires changing the contact law.

On the [return guides](RELAY.md) one prior unit fills B, directly
or through U. For the locations, subtract that preparation from
each prefix where it occurs. There can be just one such issue at U
and one receipt at B. For the **price** the reader need not know
which way B was filled. Both sites have price zero. The [reader](balance.py)
therefore computes the price before disclosing the preparation.
It checks both funding locations afterwards, with the opening known.
See [the delay tests](TIMING.md) for all 12,274 meetings and the
shorter comparison on these particular guides.

## 2a · Why this is a wider measurement

D alone receives the two credits and the latest report of the
other designated clock. The prefix comparison needs cooperation
from payers farther away. It is an inference from their combined
records. It does not imply D holds their books or that a clock
signal transports the conserved price. In particular it cannot
weigh a particle, identify an electron or convert receipts to
proper time.
