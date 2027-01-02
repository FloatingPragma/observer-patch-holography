# The source predicts a fresh signal

**2a and 2b · forecast before acquisition.** Use [the same northern preparation](PROFILES.md) with one unit moved from 1739 to 1574. Reserve one grant at 1360 on a fresh copy after clearance, four times, clearing after each. Use no door survey on this copy. Repeat at both priorities and both traversals. The [survey](MOMENTS.md) on separate copies has already identified the move. Routing the inferred change on a representative with no triples split gives the following predictions.

* At the first clearance expect receipt counts 152, 156, 188 and 114 at 381, 2013, 1122 and 1465 respectively.
* The four chains should have lengths 110, 2,648, 932 and 1,099 including collection. The first should miss all four observers. Count payments starting at one on each chain. The second should reach 381 at 1,243, 1,291 and 1,299. The fourth should reach 2013 at 755, 757 and 759.

The stronger test is to recover these readings from the 50 exact boundary weights alone, using only the contact graph, initial doors, quiet opening, funding confined to the interior and the specified probes. No promise of one move or a particular source family should be necessary. The forecast concerns receipts and payment order. A hop has no assigned duration.

## Results

**All 6,281 exterior totals and all 4,789 payments matched.** This includes 192 exterior stations whose totals changed. At 381 and 2013 the earlier receipt counts were unchanged, yet the first pulse went from 3,124 payments and visits to both, to 110 and visits to neither. The four lengths and every listed visit matched at both priorities and both traversal orders. The acquisition stores the held counts and full paying chains. The forecast above was fixed before the fresh trials, using a representative with the inferred move. The proof and replay below give the stronger result.

[Held records](prediction.json.gz) · [Acquisition](acquire_prediction.py) · [Prediction and comparison](prediction.py) · [Measured source](MOMENTS.md)

### Why the source is sufficient

The observers know the contact dictionary, initial doors and [50 exact weights](MOMENTS.md#remove-every-unreported-complete-turn) from a separate survey of the same preparation. They assume nonnegative integer grants confined to the 145 interior sites I, complete clearance and the usual cyclic service. They need no grant locations or promise that only one grant moved.

Let $D=3\,\mathrm{Id}-A_{II}$, $C=A_{BI}$ and call the unknown grants q. There is a nonnegative vector $z=D^{-1}q$ with $Cz=\mu$. Nonnegativity follows from averaging with a nonnegative source and zero boundary.

1. **Read the fractions from outside.** At a boundary station v the neighbouring interior values sum to $\mu_v$. At an interior station u they sum to $3z_u$ modulo one since $q_u$ is an integer. If just one neighbouring fraction is unknown, subtraction determines it. Starting outside, successive layers determine 23, 28, 24, 20, 17, 13, 8, 7 and 5 fractions. That is all 145. This is a check on this region.
2. **Find one representative.** Start x at those fractions in $[0,1)$. Whenever $3x_u$ is below the interior neighbour sum, raise $x_u$ by the smallest integer that repairs the inequality. This stays below or equal to every feasible z by induction, since its entries have the same fractions. It stops after finitely many increases at $x_0$. Now $q_0$ with interior $Dx_0$ and boundary $\mu-Cx_0$ is nonnegative and integral. Elsewhere it is zero. In both trials 92 units are inside and 95 on the rim. These locations are for calculation only.
3. **Count issues once.** Route $q_0$ by the specified doors to clearance. In both trials the minimum inside is 128 issues. The last paid doors form a forest leading to collection, checked directly. Write $m_0$ for the issue counts.
4. **Recover the whole class.** Extend $k=z-x_0$ by zero outside. This is a nonnegative integer vector. For any compatible actual grants, $q-q_0=(3\,\mathrm{Id}-A)k$ on the full component, taking q zero outside I. Thus $m=m_0+3k$ satisfies every balance equation for q. The extra issues are complete turns, one extra issue per neighbour per turn. Every affected site was active in the representative. Hence the last doors are unchanged.

Why must the service actually give m? A first issue exceeding m is impossible by balance, since no sender has yet exceeded its count. If it clears short, the unused tails of the proposed rotations balance at every site. They cannot send to collection, or to any finished site. The last doors in these tails would form a cycle, contrary to the forest. This proves exact counts without assuming the extra turns could all be paid first.

Every exterior issue total therefore equals the representative total. Each actual exterior receipt count also equals that total because all actual funding is inside. The synthetic 95 rim grants must be left out of this last conversion. At every station, inside and out, the next door is identical across all compatible preparations. With one extra unit there is a unique next payer at each step until collection. Induction predicts the four entire chains, or any sequence of such probes clearing one at a time.

### What remains distinguishable

The result does not fix the earlier order of postings. In a separate [service replay](profiles.py), start with no split triples. Replace one unit at each of 432, 570 and 574 by three at 501. These are its three neighbours, so every harmonic weight agrees. At normal priority all exterior totals agree but **255 exterior books differ**. At 381 posting 12 changes from a receipt to an issue. At 647 the date on page 8 changes from credit 111 to 112.

This distinction matters for OW-27. The proof fixes the payer sequence of a fresh signal. It gives no time per payment and no physical bearing. A clock sensitive to earlier order can distinguish preparations with equal weights. The identity of this paid signal with light and the relation between the admitted units and active mass remain open.

Run **python3 -IBS prediction.py** here. Use **python -B acquire_prediction.py** in the simulator environment to repeat the held trials.
