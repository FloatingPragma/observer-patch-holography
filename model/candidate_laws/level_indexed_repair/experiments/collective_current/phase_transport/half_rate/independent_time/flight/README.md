# Which travel times can the observers compare?

**2a and 2b · OW-27 · retrospective, level-indexed repair v0.1.** On the five four-mark releases of the [price mode](../CLOCK_BILLS.md), equal-length chains of payments between the same observers have equal total delays under the [midpoint assumptions](../MIDPOINT.md). Length here counts transfers. We can allow a different unknown price in **each direction** of each link. With a repeatable local handling time at each observer, the result also predicts a null difference in travel time between the two directions around either of two circuits. Individual flight durations remain free.

## Which readings?

Use the [passive archive](../passive.json.gz) on openings 1, 12, 54, 71 and 84, on both bounded Level 202 placements and the complete Level 5 sphere. Work separately in each setting. A mark is one local intake, a group of receipts before the next issues. Pair payments by directed door, ordinal and payload. Reversing priority reverses the order in each intake and preserves the ensuing issues. Assume such reversals identify an exact common arrival date and that priority alone does not move those dates.

Use 13 observers. In Level 202 names, take the two circuits

* 65180, 65171, 65174, 65173, 65178, 65183, 65180,
* 65174, 65169, 65264, 65271, 65266, 65173, 65174,

plus the pairs 65180–65157, 65169–64136 and 65266–65277. The [reader](read.py) checks both priorities, all 28 directed links and the corresponding Level 5 names. Include payments for which both the sending intake and the destination intake have numbers 1 through 80. This gives **15,687** matches over 15 settings, counting paired priorities once.

## What is forced?

In a comparison chart let $g_{uv}$ be the elapsed time from intake at $u$ to receipt at $v$ of a payment in the ensuing burst. Assume it is positive and repeats on that direction within the tested part of one release. It includes handling. No equality across links, between opposite directions or between preparations is assumed.

Take each intake as a vertex. For each matched payment impose $t_{v,j}-t_{u,i}=g_{uv}$. Sum around any walk returning to its starting vertex, subtracting on backward steps. Each such sum vanishes. The reader builds a spanning forest and reduces the resulting integer equations modulo two. In **every setting** the rank is 15 modulo two, hence at least 15 over the reals.

A price of one on each direction works. The reader checks consistency around every walk and finds offsets of the connected components preserving local order, allowing a unit of space per intake. Thus the equations allow
$$
g_{uv}=D+\phi_v-\phi_u.
$$
Indeed rescale the witness by $D>0$ and shift every intake at $u$ by $\phi_u$, keeping prices positive. These directions span 13 dimensions since the station graph is connected with both directions present. At most $28-15=13$ survive. This proves the formula for every admissible set of prices.

At 65180, two-step returns through 65171 and 65157 alternate on the [two-clock experiment](../MIDPOINT.md). The reader verifies the first eleven gaps. Each costs $2D$. On the observed four-mark word the sampled period is therefore $8D$. This sets the passage scale relative to a local mode while leaving frequency aliases and any identification with proper seconds open.

## A receipt that can falsify the comparison

On opening 1, first Level 202 placement, restrict the equations to intake numbers through 74. They allow price 33 on 65271 to 65264 with all others 32. At intake 73 of 65174 the paths via (65169, 64136, 65169) and (65173, 65266, 65271) lead to 65264. The altered prices predict a difference of one. Both payments actually reach **intake 75**, in opposite orders under the two priorities. Including intakes through 75 raises the rank from 14 to 15.

As a separate check, keep the passage prices for two later routes on each placement. Start the routes at the same intake. All their intake numbers exceed 80. The formula predicts a coincidence at their common destination because both routes have the same number of transfers. On the first placement start at 65171's intake 83. Go via (65180, 65157, 65180) or (65174, 65169, 65174). The two returns meet at 65171's intake 85. The other placement gives the coincidence at 65174's intake 89 and Level 5 at 1576's intake 90. The reader checks each of the five openings on each placement. The late routes were selected on archived records. The equality predicts that they meet given the two chains, without predicting their existence or the intake number.

## What remains free?

If $g_{uv}=h_u+f_{uv}$ with fixed local handling $h_u$ and travel time $f_{uv}$, each circuit has equal flight totals in its two directions. Handling cancels because both routes visit each observer once. Also $f_{uv}+f_{vu}=2D-h_u-h_v$. The alternating sum of these round-trip flight times on either six-cycle is zero. Neither conclusion needs equal handling or reciprocal travel.

Conversely choose any $0<a_u<D$. Shift the equal-price witness's intake at $u$ by $a_u/2$ and use $h_u=D-a_u$. The reciprocal flight time is then $(a_u+a_v)/2$. The order of local intakes and ensuing bursts, all coincidences and the sampled mode at intake marks agree. Even a common flight fraction can range over the whole open interval from zero to one. The price measurements on stopped copies contain no independent phase reading between receipt and issue. An elapsed reading within a response interval would separate these choices. These claims concern the specified contacts. They supply no geometry of the full sphere, proper-time reference, source-dependent delay or bending.

Run `python3 -IBS read.py` here. The replay uses only the standard library and the archived journals.

[Allow the delay to depend on the number of jobs](JOBS.md) for the 15-observer test.
