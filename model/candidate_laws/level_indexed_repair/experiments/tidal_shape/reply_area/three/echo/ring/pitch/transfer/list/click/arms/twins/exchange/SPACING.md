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

There is a local ambiguity even with both sponsors active. Keep the [original 21/38 preparations](../README.md) with both sponsors funded at release. Independently vary the starting doors at 19 and 40. Among their three issues per turn, one reaches the ring and two go to the collector. Can 23 tell whether 40's payment came first, second or third?

**All nine choices agree on the six other workers' complete signed books and all receipt-count reports reconstructed from them and the sponsor books.** At the sponsors the receipt positions and reports also agree. Their own issue doors distinguish the choices. In particular, 40 can report which issue reached 23. It takes just the first triple. Thus equal records at 23 leave the sender's working position open.

This follows through every complete triple in this apparatus. Fix the inputs to the start of service. Each sponsor can afford three issues. The working payment carries the same known receipt counts wherever it occurs within that triple, because no receipt intervenes. The remaining two payments go to the collector. Rotation therefore leaves the recipient, its incoming payment and its carried marks unchanged. With the same receipt priority the other workers see the same inputs and make the same responses. The additional grant at 23 is triggered by the same numbered receipt and the argument repeats. It relies on full triples and on triggers that cannot inspect a sponsor's issue position.

The [control](door.py) checks all 40 groups of nine. Vary priority, leave the sources empty or fill either or both directly, and omit the pulse or pay 23 after payment 64, 65, 66 or 67 from 40. We [register 23 with 40](door.json.gz) in 360 fresh releases under both service traversals. Both report lists agree exactly with reconstruction, as do the earlier reports for 19 with 40. Use `python3 -IBS door.py` or add `--native` with `python3 -IB`.

A deterministic interval ratio read solely from 23's tested book and marks must agree across these preparations. This establishes a premise for testing local clock proposals. A physical duration that uses a further comparison with 40's issue positions can still differ.

[Replay the door comparison in the Collider](https://ldc.floatingpragma.ai/?view=openwave&experiment=issue-door)
