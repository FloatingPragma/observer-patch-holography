# When can seven payments share the bit?

**Domain.** Use the surveyed working graph with opposite lanes, three cyclic doors and the [ordinary service rule](../../SPEC.md#opening-and-service). Start with one resident per working station except two empty readers B and C. Supply two extra units in total. The only difference between message alternatives is the initial bit at writer S. Everyone else starts unmarked. Hands, funding, service and readout are independent of the message. Success means that B and C can each recover the message from the mark on their first receipt. The bill includes every payment through clearance.

## From a shared bit to six crossings

The mark never changes affordability or direction. In the marked trial a receiver can acquire it only from a marked payer. Following the first such receipts back to S therefore yields a rooted tree. Prune all branches except those reaching B or C. The surviving paths meet at a fork J, possibly a terminal. Each edge is on two of the three terminal-to-terminal paths. If all three measured distances are four, the tree uses at least (4 + 4 + 4)/2 = 6 marked payments.

The same six is sharp for a weaker, fractional problem. Give every undirected working link a nonnegative capacity. Require at least one across every cut separating terminals. Around each terminal take the cuts enclosing that site alone and its closed one-step neighbourhood. These six edge boundaries are disjoint because the terminal distances are four. Their sum costs at least six. Conversely, place half a unit along each of the three shortest pair paths, adding capacities on overlap. Every separating cut separates two pairs, so at least one unit crosses. Total capacity is six. This calculation uses the measured graph and the unit cut requirement. It supplies no fractional payments, asymptotic coding protocol or conversion from capacity to energy.

## When the second admission can wait

The stronger integer bound is the least over J of

```
d(S,J) + d(J,B) + d(J,C).
```

The three arms of any connecting tree give the lower bound. Conversely, take three shortest arms at a minimizing J. A shared edge or a cycle would give a smaller connecting tree, contradicting the bound. Here all minimizing forks used are interior, with three separate incident edges. Set the two outward doors consecutively at J, possible for either pair by choosing the first one. Give S one unit, allow clearance at the first empty reader, then give J one unit. J retains the bit and sends it down the second arm. Each other relay pays exactly once. This attains the integer bound, using the same two units as the single opening.

## When all funding is at opening

All working sites finish with one resident on success. Each reader has taken a payment and each site retains its last unit. The total equals the number of working sites, so there can be no collection loss. At each station the initial grant count equals issues minus receipts, plus one at a reader. This allows grants even at a reader or twice at one site.

Assume success in at most seven issues. Let p, q and r be the lengths of the first-mark tree from S to J and from J to B and C. Each pair sum is at least four and even, since all terminals are on the same lane. The only possibilities are (2,2,2) or a permutation of (1,3,3). A zero arm would cost at least eight. With one issue on each tree edge, the balance above requires one grant each at S and J. With one additional payment x → y, add one grant at x and subtract one at y. Therefore y must be S or J.

* **Seven tree issues.** No other issue is available. J must receive the bit before its first service or it will spend its surplus unmarked. That requires S in lane 0, J adjacent in lane 1 and p = 1. The two disjoint three-step outward paths suffice. The [reader](read.py) checks for both paths at the same neighbour.
* **Six tree issues, no extra issue.** The bit needs two steps to reach J. Its first service is already over, so it must have paid too early.
* **Six tree issues and one more.** If y is S, J still has its initial surplus and must pay before learning the bit. That early payment could only be the extra issue, but J is two contacts from S. Thus y is J. Its only neighbours are the stem relay and the two outward relays. The stem relay cannot send twice through the same door in two payments. An outward relay x must pay J first. Its only other issue goes to its reader after learning the bit from J. Therefore its next cyclic door must point at that reader. For S in lane 1, x pays into J before J's first service and the bit arrives too late. For S in lane 0, x and the stem relay pay J in the same intake. J then has two units to spend above its floor, both carrying the bit. This succeeds exactly when the door condition holds.

All remaining cases have a demonstrated eight-payment opening. Two grants at S travel along two four-step paths meeting only at S. [Layout selection](layout.py) finds them on each of the 20 triples. For example, both switched-lane exceptions with writer 12 have a six-edge tree. With readers 8 and 18 the two outward relays 5 and 11 would next pay 16 and 14. With readers 24 and 22 the corresponding relays 9 and 21 would next pay 4 and 32. Neither case has the alternative fork with two disjoint three-step continuations.

## Independent check

[The forward search](bound.py) tests the 741 unordered placements of two grants on 38 sites for each triple. It branches on each initial hand only when that site first pays. The only moving units are those above the local floor. There are at most two. A working payment fills a vacancy or continues moving. Both lanes, the first and all subsequent doors and every loss are accounted for. Within a sending lane changes to opposite-lane recipients cannot affect another sender. Eventual access to the bit uses union and is independent of intake order.

The search starts with the witnessed eight as an upper bound. It rejects branches that cannot improve it, those needing at least the remaining budget just to reach one uninformed reader from the nearest mobile unit, and those with two blank issues already spent. Six marked issues are necessary. It even allows late learning for the lower bound, checking first-receipt success separately on any improving witness. The explicit native deliveries and [reconstructed local books](read.py) give the matching upper bounds under both receiver priorities. This proves the prices for these preparations. Different memory rules, service permissions or extra resources require a new comparison.
