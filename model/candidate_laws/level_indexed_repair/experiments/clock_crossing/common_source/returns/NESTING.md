# Which clock bands can two observers actually share?

**Level-indexed repair v0.1 · 2a and 2b · Complete Level 1.** The final law remains open. On opening 63450 two observers alone rule out every dating in which each one's longest receipt gap is at most twice its shortest. They need no steady payer, stationary travel time, common origin or third book. Here a dating puts the compared events in one increasing coordinate. It need not give the proper times of the two observers.

## The four reports

Use the [opening procedure](README.md) with one extra unit at each even station. Register 138 at home 69, lane 0 and 109 at home 54, lane 1. Brackets give local receipt numbers. The [predictions](NESTING_PLAN.md) selected these intervals after reading the payment tapes and before running the native paired readers.

* At 109[66] the reader knows mark 54 of 138. At 138[55] the reader knows mark 68 of 109.
* At 138[48] the reader knows mark 57 of 109. At 109[58] the reader knows mark 50 of 138.

A mark comes from a strictly earlier receipt. The two readers can therefore compare

    138[54] < 109[66] < 109[68] < 138[55]
    109[57] < 138[48] < 138[50] < 109[58]

Each observer has a single gap containing two gaps of the other. Write $m_A,M_A$ for the least and greatest gap at 138, and $m_B,M_B$ at 109. Then $M_A>2m_B$ and $M_B>2m_A$. Hence $(M_A/m_A)(M_B/m_B)>4$. At least one of the two factors exceeds two. Independent fixed changes of units cancel from the product.

### What the last eight payment bytes miss

The interval starting at 138[54] has the same local payment word as the one starting at 138[48]. Compare from five entries before the starting receipt through the next receipt inclusive. At 109 the same repetition occurs on 57 and 66. The two starting credits at each station agree modulo three. If the local price can depend on the station, these eight bytes and the three-sector dial only, each station must assign equal durations to its two occurrences. The first chain then demands a longer gap at 138, the second a longer gap at 109. This contradiction survives any fixed positive conversion at each reader.

The denser opening 63449 gives the same obstruction in a different pair. At home 33, lane 0 and home 36, lane 1, the native marks give

    66[240] < 73[263] < 73[264] < 66[241]
    73[266] < 66[243] < 66[244] < 73[267]

The repetitions here occur three credits apart. Both experiments retain their four comparisons and repeated words under reversed intake priority. Earlier payments, the delivered peer marks and a variable change of units can distinguish these intervals. The result excludes only the specified clock class.

## A complete test for two finite books

Suppose each consecutive gap has its own proposed closed band $[l_i,u_i]$ in comparison units with $0<l_i\le u_i$. Include the local orders and all strict reports between the two books. Assume they form a partial order. No other dating constraints enter.

**Criterion.** For every enclosure $A_i<B_k<B_l<A_j$ the sum of the upper bounds from $i$ to $j$ must exceed the sum of the lower bounds from $k$ to $l$. Apply the same rule with the readers exchanged. These checks are necessary and sufficient. The latest known credit of each peer suffices. For given $k,j$ use the latest $i$ reported by $B_k$ and the latest $l$ reported by $A_j$. They give the shortest allowed outer span and the longest forced inner span for those endpoints.

**Proof.** Necessity follows by subtraction. For sufficiency draw a directed edge $x\to y$ of cost $c$ for $t_y-t_x\le c$. Each consecutive gap gives a forward edge of cost $u_i$ and a backward edge of cost $-l_i$. Each strict comparison between books gives a strict edge of cost zero pointing from later to earlier. Include all such comparisons implied by the order.

Feasibility requires every cycle to have nonnegative cost and each cycle containing a strict edge to have positive cost. This suffices. On a finite graph reduce every strict cost by a common small positive amount, small enough to preserve nonnegative cost on each simple cycle. Shortest path distances from an extra vertex connected to all events by zero-cost edges then give dates satisfying every constraint.

A cycle inside one book has nonnegative cost since a crossing of a cut in both directions costs $u_i-l_i\ge0$. In a mixed cycle keep the starts and ends of the local pieces on each book. Sort the two lists on each book and connect them in order by direct local paths. This can only reduce the total local cost. Across any cut the net crossing count is fixed by the lists. Sorted pairing removes all opposite crossings across that cut.

Sort the starts and ends of the strict edges in each direction as well. This keeps them valid. If two edges cross in the two lists, the earlier of the two later events was already after the later of the two earlier events. Both new comparisons follow by local order. Sorting by exchanges proves the claim, including repeated endpoints. All four sorted matchings now connect equal list positions. The new cycles each have just two strict edges.

For such a cycle write the strict relations $A_i<B_k$ and $B_l<A_j$. The local pieces go from $A_i$ to $A_j$ and from $B_l$ to $B_k$. They cannot both run backward or stay still because that would contradict the order. If both go forward or stay still the cost is positive. If one goes backward the cost is exactly the outer upper sum less the inner lower sum. The criterion makes it positive. Therefore the original mixed cycle has positive cost too.

## How far from uniform?

Let $r$ be the greatest ratio of enclosed B gaps to enclosing A gaps and $s$ the reverse, taking zero for an empty list. A constant band at each reader fits exactly when $M_A>r m_B$ and $M_B>s m_A$. For proposed spreads $K_A,K_B\ge1$, set $M_A=K_A m_A$ and $M_B=K_B m_B$. A positive ratio of floors exists exactly when $K_A K_B>rs$. Indeed it must exceed $r/K_A$ and, for $s>0$, be below $K_B/s$. Thus the infimum product is $\max(1,rs)$. The endpoint is possible only for $rs<1$.

| Seed | Priority | A, B | $r$ | $s$ | Infimum product | A interval enclosing B at $r$ |
|---|---|---|---:|---:|---:|---|
| 63449 | ordinary | 66, 73 | 3/2 | 1 | 3/2 | 244–246 encloses 267–270 |
| 63449 | reversed | 66, 73 | 2 | 1 | 2 | 237–238 encloses 259–261 |
| 63450 | ordinary | 138, 109 | 2 | 2 | 4 | 54–55 encloses 66–68 |
| 63450 | reversed | 138, 109 | 2 | 2 | 4 | 54–55 encloses 66–68 |

These are measured constraints on dates. The change from 3/2 to 2 on 63449 shows that the instrument order matters. In particular a change in the bound alone cannot identify gravity. The [earlier paired experiment](../../../../openRSI/switch/BEATS.md) used a prepared return train. Here both readers use only the delivered marks on finite releases. A third clock can impose additional constraints.

**Change the event.** At each group close retain the number of complete peer groups reported so far. Reversing the order of receipts within a group cannot change this reading. The report at the close retains the maximum delivered mark. A worker only issues after processing the group. On 63449 the ratios become $3/2$ and $7/5$ under both priorities, giving product $21/10$. The product on 63450 stays at 4. Counting closes removes that dependence on priority and still excludes uniform periods.

The two-book assumption matters. Suppose a single gap at A lasting at most ten contains a gap of at least six at B followed by a gap of at least six at C. All pairs separately pass, even including the implied comparisons. Both gaps together cannot fit.

## Independent checks

Run `python3 -IBS nested.py` here. [The pair reader](nested.py) first uses only two payment words and two native report columns. It checks all four containments per seed across the two priorities. Then it compares every report with an independent traversal of the whole network. All 1,320 entries agreed. The registrations on replicas preserved all addresses and payment bytes. Run `python3 -IB mount.py --nested` in the [law environment](../../../../README.md) for native reproduction in both work orders.

[The band checker](bands.py) separately constructs dates by relaxing the original inequalities. For integer bands multiply by the number of events plus one and require one unit on each strict edge. This preserves feasibility since a simple cycle contains fewer strict edges than the multiplier. On each row the checker rejects the limiting bands and constructs strict dates just inside the feasible range. The [tests](../../../../test_balanced_returns.py) compare both methods on all 175 consistent report pairs of three credits each and all 81 choices of four bands from $[1,1],[1,2],[2,2]$.
