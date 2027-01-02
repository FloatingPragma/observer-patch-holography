# How often must someone intervene?

**2a and 2b · bounded Level 202, opening 1486.** Hide the funding marks and command boundaries of the [paired admissions](PAYMENTS.md#what-was-measured). Retain each of the eight complete ordered words of issues and receipts. Even with arbitrary funding amounts between services, observer 3 on preparation 0 can infer **at least 15 separate grants at 3** from its own word. Pooling the books also forces at least eight grants at 10. The records rule out one release followed by unassisted evolution for this preparation and instrument.

## The test

Take the first 20 paired admissions in each of the [four recorded continuations](cycles.json.gz), starting at the specified clearance. Preparation is the command bit of the opening. Use the same apparatus, initial doors and intake priority. A word keeps every numbered issue and every receipt slot in local order. It gives neither the grouping into visits nor the external grants. We require equality of these words only. The full funding journals could distinguish the alternatives.

A competing program may grant any nonnegative integer amounts to 10 and 3 at any committed half-service cut, including the initial one. It need never wait for clearance. Count one intervention at a site per cut giving it positive funding. A cut funding both counts once in the last column. Start with one unit per worker and finish cleared. At each site the excess of issues over receipts fixes the total admitted there, 20 at each source and zero elsewhere. There is no requirement of matching admissions along the way.

| Preparation | Next lane at clearance | Minimum at 10 | Minimum at 3 | Minimum cuts funding either |
|---|---|---:|---:|---:|
| 0 | 1, recorded | 8 | 15 | 15 |
| 0 | 0, control | 8 | 15 | 15 |
| 1 | 0, recorded | 11 | 11 | 12 |
| 1 | 1, control | 11 | 11 | 11 |

Each row holds for both intake priorities. The [replay](anytime.py) gives an explicit program attaining all three minima together in each row. It reads the lane assignments and initial lanes from the [paired burst archive](bursts.json.gz). The alternate initial lanes are tests of sensitivity. The competing programs are deductions from the [same service rule](../../SPEC.md) with [interrupted funding](../../continuation.py).

## What one site can prove

At the end of a maximal run of one or two issues the visit paying the final issue must have spent all spare stock. Otherwise it would have made a further issue in that visit, up to the cap of three. Immediately after the run cumulative funding therefore equals issues minus receipts. Starting at zero, each strict rise between these readings requires at least one positive grant. For 10 and 3 respectively the counts are 6 and 15 on preparation 0, then 10 and 6 on preparation 1.

## What pooling adds

For a lower bound on interventions per site, move every grant to just before the next visit of its funded site. Merge grants to the same visit. This cannot increase the site's intervention count. Between admission and that visit the site can receive, but its funding cannot affect any issue. Only its balance at its next sending opportunity matters. Delete any two consecutive empty half-visits. The next lane and all eight words are unchanged. These reductions need not preserve the number of joint cuts.

The finite search stores the consumed length of each word, cumulative grants at 10 and 3, next lane and whether the preceding visit was empty. Only one source is on the active lane, 10 on lane 0 or 3 on lane 1. Try every cumulative grant total at that source from the current total through 20. Spare stock is cumulative funding plus receipts minus issues. Each active worker must post the smaller of three and its spare stock. Check those next issues, route each to its destination, then require the resulting receipts in priority order as the next bytes of each receiving word. Reject any mismatch or a second consecutive blank.

A nonempty visit consumes at least one byte. After a blank the next visit must consume one. Thus recursion ends, with fewer than 2,000 distinct search states per preparation and priority including both lanes. At the full words accept only exhausted totals. Minimize the number of positive increments at each source separately over successful continuations. This proves both site bounds even if the search admits an initial blank at a settled bank.

Every joint program needs at least the larger site count. There is one extra obstruction. For preparation 1 starting on lane 0, eleven cuts would have to fund both sites every time. A settled bank needs positive funding to restart, so 10 would issue on the very first visit. Requiring this first payment in the same search forces **at least 12** interventions at 10. This excludes eleven joint cuts. For the upper bounds the replay runs the four listed schedules directly, checking the initial funding, every actual stop, positive intervention counts, exhausted balances and exact eight words. The 12-cut witness starts by funding 3 alone.

## What the contacts cannot tell 10

Keep the [39-issue question](PAYMENTS.md#what-changes-on-the-observers-issue-clock). At 10 mark an issue exactly when it is the first issue after a local grant and goes to the collector. Count an issue only once. All issue numbers below start at one.

| Preparation | Recorded hits | Hits in the minimum programs | Possible hit counts given the same words |
|---|---|---|---|
| 0 | 6 | 12, 27, 33 | every integer from 0 to 10 |
| 1 | 1, 7, 10, 13, 16, 22, 28, 34, 37 | 1, 13, 16, 22, 28 | every integer from 1 to 13 |

The search unions the attainable sets of hit positions and takes their sizes for the possible counts. A positive grant at 10 in the reduced program ensures an issue at that visit. Add one exactly if the first door pays the collector. Moving and merging grants at a visit preserves this mark because no issue of that site intervenes. For attainability, if a reduced program starts with a blank, its second visit must be funded at the other source. Move that grant to the initial cut to restart the bank. It cannot change the first visit. No two blanks follow one another, so the program can run until the words finish, then settle.

In particular, 10 can distinguish the recorded preparation 0 drive from the minimum witnesses by checking for a local grant between issues 5 and 6. The comparison requires the funding record. An apparent cycle inferred solely from these contacts cannot certify the grant-dependent clock or a self-starting material frequency.

Run `python3 -IBS anytime.py` here.

## The exact ambiguity over any number of turns

Concatenate k copies of the target eight words, $k\ge1$, with one initial clearance and one required final clearance. Do not tell the decoder any intermediate cuts. Permit the same grants as above, with totals now forced to $20k$ per source. There are $39k$ issues at 10. The numbers of **independently variable binary answers** on this clock are exactly
$$
  \boxed{11k-1\quad\text{on preparation 0},\qquad 13k-1\quad\text{on preparation 1}.}
$$
Every assignment is attainable on each priority and from either starting lane. Independence here means freedom to choose any bit string. No probability law on programs is assumed.

**Upper bound.** Only the thirteen collector positions per copy qualify. In preparation 0, issues 3 and 24 of each copy are each the only issue between two receipts at 10. The final issue $39k$ follows a receipt and ends the word. None can be the first issue after a grant. Otherwise the receipt and the grant together would require at least two issues in that visit, since no issue spent either in the meantime. In preparation 1 the first issue is a collector issue before any receipt and must be funded. These restrictions leave the stated numbers of choices. The last collector of an interior copy in preparation 0 is followed by a further issue. One cannot impose the final constraint there.

**Sharpness.** Write A for the eight words of the first paired admission and B for the remaining nineteen, with concatenation taken separately at each site. The target factors as
$$
 (AB)^k=A(BA)^{k-1}B .
$$
Use the same finite search on each of these three fragments, **requiring** a cleared end for the construction. The recursion now keeps the entire mask of hit positions. At a funded visit of 10 with collector first, insert the bit at one plus the number of issues already consumed. Union the resulting sets over all successful branches. The [reader](anytime.py) checks the following cardinalities on both starting lanes separately, for each priority.

| Fragment | Funds per source | Masks on 0 | Masks on 1 |
|---|---:|---:|---:|
| A | 1 | 1 | 1 |
| BA | 20 | 2,048 | 8,192 |
| B | 19 | 1,024 | 4,096 |

The hands after A are the initial hands for BA and B. The [turn calculation](../phase_marks/DOORS.md#predicting-the-eight-answers-from-the-source-distribution) restores them after BA under every matching cleared program. The ending lane may depend on the program. Whatever it is, the next fragment realizes the full number of choices. The hit in each fragment depends on its own grants because settlement leaves no pending funded issue. Distinct mask choices in separate fragments give distinct full masks. Multiplication reaches the upper bound. This is a finite induction on the service rule, with sufficient journal capacity for each finite trial. The native observations cover two turns.

For example, on preparation 0 with k = 2, the **same** eight words permit $2^{21}$ different hit strings. Imposing a clearance halfway leaves only $2^{20}$ strings. One extra choice appears at issue 39. A fixed-length binary report resolving all the ambiguity needs at least the displayed number of bits by counting. It suffices to report at each free position whether a grant arrived since the preceding issue. Only one bit of the funding book settles the question at issue 6.

**Consequence for thermal inference.** On preparation 0 one may have no grant-defined hit, or just a single hit at issue 6 in all $39k$ issues. The latter pattern can recur by clearing and choosing another qualifying program, since either starting lane works. Under the additional [sharp thermal hypotheses](HEAT.md) with uniform phase, the latter test would require dimension divisible by $39k$. The former admits the identically zero projector in one dimension. The comparison concerns the hit question alone. Assigning this extra memory cost to the common contact words would count information carried by the hidden program. The balance and the local grant record are available to an observer who keeps them. The exact ambiguity applies to the specified contact projection.

**Direct check.** On the actual initial lane of preparation 0 and k = 2, [the native replay](gather.py) obtains no hit, only issue 6, and only issue 39 on three programs. It checks both priorities and both traversals. The eight words agree byte for byte with [the prior paired archive](cycles.json.gz). The reader uses the native funding journal at 10 to distinguish the programs. The program selecting issue 39 must keep the first turn open across that boundary.

## A control for inferring a variance

At 10 sum the hit indicators on issue 6 of each turn of preparation 0. Keep all other hit positions zero. The theorem allows every k-bit vector even requiring clearance after each turn. Let the laboratory choose the vector by a private lottery. All eight ordered contact words and total funds remain fixed.

* Independent fair choices give mean $k/2$ and variance $k/4$.
* Repeating a single fair choice gives the same mean and variance $k^2/4$.
* For even k, a uniform choice of exactly half the positions gives identical one-bit marginals and variance zero for the sum.

A joint reading on issues 6 and 45 separates these ensembles statistically. The two-hit probabilities are $1/4$, $1/2$ and $(k-2)/(4(k-1))$ respectively for even k ≥ 2. This complements [19's two-donor comparison](GRANTS.md). Here **every** function of the fixed eight contact words is constant. The three variances come entirely from which grants the laboratory chooses to deliver. Quadrature of the marked sum by itself therefore cannot establish a source variance supplied by the law. An observer with the funding journal has an additional comparison.
