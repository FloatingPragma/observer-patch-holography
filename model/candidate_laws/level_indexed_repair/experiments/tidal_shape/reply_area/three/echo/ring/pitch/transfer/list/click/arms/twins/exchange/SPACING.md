# The blank tests the sponsor clocks

**2b.** In the [exchange](README.md), 19 and 40 record each issue on their own clocks. Can they reuse the [earlier clock conversion](../../../../../../../../../../../../../openRSI/switch/transit/intake/dial/radar/inquiry/RELAYS.md#spacing-every-issue) when the other sponsor starts? Keep the working door third at 19 and second at 40. Assume equal issue intervals $T/3$ at both, a common delay $d$ on matched payments and strict order within each book. Write the working dates as $A_i=iT$ and $B_i=iT-p$ in comparison units. The preparation names the first sponsor. We use no cross-clock date for either grant.

Let $j=0$ when 40 starts and $j=1$ when 19 starts. The exact region across all 1,620 runs per start, and separately across just the 50 selected runs per start including blanks, is

$$
0<d<T/6,\qquad d<p+jT<5T/3-3d.
$$

A single lead across both starts on this panel therefore works for $d<p<2T/3-3d$. The earlier menu requires $2T/3+d<p<T-d$. **Keeping the same ordinal alignment across both menus fails.** Reducing the lead by one turn whenever 19 starts transfers the entire earlier region to every run here. This is one compatible alignment. The books leave other alignments possible.

At $T=3000$ the first three columns below test weak order at boundary points. The last tests strict order. Entries count compatible books at the original, unshifted lead.

| First sponsor | $(2000,0)$ | $(3000,0)$ | $(2500,500)$ | $(2500,100)$ |
|---|---:|---:|---:|---:|
| 40 | 1,620 | 1,620 | 1,620 | 1,620 |
| 19 | 1,620 | 1,441 | 830 | 1,441 |
| 40 selected | 50 | 50 | 50 | 50 |
| 19 selected | 50 | 48 | 23 | 48 |

The two strict failures among selected runs are **both blanks** at 10/3 with reversed receipt priority. In opening `00000121`, 8 receives $A_9$ before the first payment from 3. Common delay orders those issues the same way. Then 3 pays 10, 10 pays 23, and 23 pays 40. Observers 10 and 23 each forward after receipt. Observer 40 receives before its issue immediately preceding $B_{10}$. Thus $A_9+3d<B_{10}-T/3$, forcing $p<2T/3-3d$ even though all 80 selected nonempty runs accept the strict point.

## Finite check

Run `python3 -IBS spacing.py`. Each receipt uses its matched issue date plus $d$. Consecutive entries give inequalities between issue dates. The [checker](spacing.py) verifies acyclicity and propagates the strongest path bounds from each fixed sponsor issue to the next fixed issues. These bounds suffice because a finite acyclic graph allows a small positive margin on all edges whenever every fixed-endpoint path has positive slack. Unanchored initial issues can be placed sufficiently early.

At $d=0,100,500$ the greatest lower bound and least upper bound on $p+jT$ are $d$ and $5000-3d$, and the least same-sponsor slack is $1000-2d$. Each path bound is affine. A path attaining an extremum at 100 must attain both endpoint bounds since 100 lies on the straight interpolation. The endpoint bounds suffice throughout by convexity. The same-sponsor path excludes $d\ge500$ under strict order.

These are compatibility limits on observer comparisons. For example, an independent receipt certifying that 40 completed its first triple before 19 issued once would give $B_1+T/3<A_1-2T/3$, hence $p>T$, excluding the earlier triangle on that start. A serial grant schedule alone supplies no such receipt. Equal spacing, common delay and their relation to physical flight time remain open.

## What the phase measurement adds

Keep the same inequalities and apply the [projection](alignment.py) to the records of the [single grant](README.md#what-one-grant-reveals) and the [three-grant split](SPLIT.md). Run `python3 -IBS alignment.py`. The 360 single-grant and alternate-registration records admit exactly the same joint region per start as above. **The 80 split records narrow it.** For each start, across its 40 split trials, the exact condition is

$$
0<d<T/6,\qquad d<p+jT<T-d.
$$

For the split, the upper envelope of allowed leads has fallen from $5000-3d$ to $3000-d$ at all three test delays. The lower bound and same-sponsor slack are unchanged. The same affine-path argument applies. All four earlier witnesses pass after the one-turn adjustment, including both boundaries of the earlier lead triangle in the weak test.

This time even the split records alone rule out a fixed $p$ for the two starts. The 40-first lead lies in $(d,T-d)$ and the 19-first lead in $(d-T,-d)$. **If both starts preserve the fractional phase, exactly one turn separates their leads.** This follows because the first interval has width below $T$ and the second is its translate by $-T$. No choice of phase inside the interval is selected. A shift of the same amount at both clocks does not change the lead. The change of lead accounts for which working issues correspond across two different preparations.

For example, at $T=3000$ use $p=2500$ or $-500$ according to the start. Both $d=100$ and $d=200$ fit every run here and the earlier menu under its original alignment. These are different predictions for a measured payment delay. A clock conversion that makes them indistinguishable on the existing books still leaves a physical comparison open.

## What 23 can tell about 40's working issue

**Observer 23 can tell on its very first receipt when registered directly with 40.** The earlier comparison omitted a field visible to the receiver. We compared the signed payments and the carried receipt counts. Those agree. The direct frame also carries the sender's first paid door.

Keep the [original 21/38 preparations](../README.md) with both sponsors funded at release. Vary the starting doors of 19 and 40 independently. Of each sponsor's three issues per turn, one reaches the ring and two go to the collector. Stop immediately after 40 pays 23 and before 23 issues. Read 23's first journal entry. Resume until 40 receives the reply at its own entry ten.

| First door reported to 23 | Latest credit of 40 known at 23 | Which issue reached 23? | Echo at 40 | Initial preparations |
|---:|---:|---:|---:|---:|
| 0 | 0 | Third | 0 | 24 |
| 1 | 0 | Second | 1 | 24 |
| 7 | 0 | First | 7 | 24 |

The values 0, 1 and 7 are door labels. The working door at 40 is the third in that cycle. This predicts the ordinal in the table from 23's `peerFirstGateway` alone. The sender's `firstGatewayEcho` is absent at the first stop and returns the same label at the second. See the [direct transfer](../../../../../../../../../../../../../service.c#L52-L63) and the [journal](../../../../../../../../../../../../../engine.py#L330-L341). The [native records](frames.json.gz) cover all 72 distinct initial preparations under both service traversals. The control without a pulse and the four later pulse choices have the same prefix. [Check the inference](frame.py) with `python3 -IBS frame.py` or repeat the stops with `python3 -IB frame.py --native`.

**Mask the frame and repeat.** All nine combinations of starting doors agree on the signed books of the other six workers and every reconstructed receipt-count list. Each sponsor can pay a complete triple. No receipt intervenes between its three issues. Rotating the starting door therefore leaves unchanged the recipient of the working payment, the receipt counts it carries and the two payments to the collector. With fixed priority the other workers see the same transfers. The optional grant at 23 is triggered by the same numbered receipt and the argument repeats. This uses full triples and triggers insensitive to the door label.

The [masked control](door.py) checks 40 groups of nine. Vary priority, leave the sources empty or fill either or both directly, and omit the pulse or pay 23 after payment 64, 65, 66 or 67 from 40. We [register 23 with 40](door.json.gz) in 360 releases. Both receipt-count lists agree with reconstruction, as do the earlier lists for 19 with 40. Run `python3 -IBS door.py` or `python3 -IB door.py --native`.

An interval estimate using only these masked records must agree across rotations. A clock using the actual direct frame can distinguish the rotations. This supplies an issue position. The duration between two issues remains open.

[Replay the door comparison in the Collider](https://ldc.floatingpragma.ai/?view=openwave&experiment=issue-door)

## When can 23 tell the receipt priority?

The direct frame reveals the **starting door**. It does not reveal **receipt priority**. The first expanded journal entry at 23 in the direct experiment is identical in each of the 36 pairs differing only in priority. Reading a raw priority index as an extra visible label would give 23 information missing from that entry.

A local comparison recovers the setting on all 3,240 [main releases](books.json.gz). Use the ordered contacts at 23. Remember the first payer. At the first intake with more than one payer, ask whether the remembered payer arrived first or last. First means reversed, last means ordinary. No numerical slot labels or starting clock alignment enter this decision.

The sponsor 40 supplies the first payment and appears once per intake. At 23 it is last in the ordinary priority order (10, 38, 40) and first in the reverse. The first shared intake is therefore sufficient. The [reader](frame.py) checks that the preceding signs and group sizes agree across each priority pair. It finds the first shared intake at 2, 3, 4, 5, 6, 7 or 8 in respectively 526, 602, 602, 674, 520, 306 or 10 releases. These are observer intake counts. A proposed clock conversion using the priority can be applied retrospectively at that point. This comparison does not establish a midpoint rule for receipts or measure physical delay.
