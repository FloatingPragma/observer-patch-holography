# Can the receivers weigh the lower line after its preparation has ended?

**A and B measure 1.705647 to 1.705957 neutral exchange units above a stationary blank.** The preparation phase is over before either timing arm starts. Turning down the internal exchange rate by half gives .852578 to .853265 on the same dimer clock. No single swap reaches these final flags. Two visits to one fixed contact can reach them without intervening tests.

[Counter and inverse](weak_revisit.py) · [Recorded signs](weak_revisit.json) · [Independent test on labelled stocks](test_weak_revisit.py) · [Continuously open contact](WEAK_UNWATCHED.md)

## Bookings and input

Use the [signed delivery](WEAK_RAIL.md) from R = 1553752691 via H = 1553752688 to A = 1553752664. The replica uses footprint 79044661257994 on `20261203-electric-seams-v1/level202-r7904`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. Prepare the normalized **difference** of the two rails. Use the [phase on the double](WEAK_INVENTORY.md#the-lowest-possible-signal-with-a-common-blank) before delivery. A accepts the four at internal price $K_c\simeq4.469746676$, probability .00316510 per launch attempt. Denote the normalized real column by $C(T,l,d)$ on a sorted colour triple and the L and D slots. A measures net charge $-e$. Neither arrival time nor any phase accrued during preparation enters the clock comparison.

Park B = 1553752667's upper at 1553752665 as in the [single-contact test](WEAK_HOPPING.md#who-compares-the-records). Use only A8 to B10. Identify the two charts by the proper turn in the replay. Both stations use the same charged column and the same neutral reference. Prepare the blank $b(T)/3$ on each of the nine D placements. The unit wedge $b$ uses the constant and the slow projections of 4 and 8 in A's chart, chosen for nonzero overlap after exploratory calculations. Its sharp internal price is $K_b=5-\sqrt5$. These settings, the coherent timing and flags are supplied on fresh replicas. Park the field steps, other material services and external pricing. Retain every signed write until the comparison ends.

The [full inventory certificate](WEAK_INVENTORY.md#count-the-whole-spectrum-near-the-threshold) gives
$$
 C(T,l,d)=C(T,d,l),\qquad \sum_{d\notin T\cup\{l\}} C(T,l,d)=0 .
$$
Thus the fixed-contact amplitude from $C,b$ to $b,C$ is zero for one exchange. This prevents a direct use of the [previous hopping formula](WEAK_HOPPING.md#which-amplitude-moves) to the lower price.

## Three comparisons

Write $i=8$ in the common chart. On sorted triples $T$ and a fourth marked position $j$, let
$$
 v(T,j)= C(T,j,i),\qquad a(T,j)=b(T)\mathbf1_{j=i},\qquad
 f(s)=a^\top e^{-is K_4}v .
$$
Use zero for forbidden positions. $K_4$ is the sum of all thirty internal exchange projectors on these 1,980 words. Each exchange acts by the permutation of the positions, including the sign of reordering the triple. The blank D normalized over nine choices gives the factor $1/3$ below. All flag tests preserve the accepted superpositions.

1. **Removal.** Expose a vacancy at B. At A select L at the mouth, send it to B, run the four remaining stocks at A for exposure $s$, test D at the mouth and project onto the blank. The first flag leaves the column $v$ since L and D are symmetric. The accepted amplitude is $f(s)/3$. If the total duration is longer, run the blank for the remainder.
2. **Insertion.** On separate copies locate L on the prepared source side A and present it to the mouth. The rest of A is parked. Start B in the specified blank. Put any spare duration here. Require D at the mouth, run B for $s$, then insert L from A into the mouth if vacant. Accept the measured real column $C$. Its amplitude is $f(s)/3$ by transposition of the real symmetric generator. A's location record is common to both delays.
3. **Pair.** Start A in $C$ and B in the blank. Spend any spare duration on those two chambers together. Exchange at the fixed mouth, run both chambers for $s$ and exchange at the same mouth again. Accept the blank at A and $C$ at B. No intermediate flag is read. The amplitude is $2 f(s)^2/3$.

All three experiments have a final signed change of +3 thirds from A's end. Park the internal clocks on holders outside the stated interval. Phase comparisons within each bank have matched service operations. Additional exposure-dependent phases in those operations would require further calibration. The two earlier costs 0 and 1/9 for delivery to A precede every timing arm.

## Why the paired amplitude factors

Expand internal evolution into permutations $P,Q$ at A,B. Write $S$ for the swap at $i$. Moving the permutations to the left of $S(P\otimes Q)S$ leaves the original swap and a swap at $P^{-1}i,Q^{-1}i$. If either station uses just one slot, its zero placement sum kills the amplitude. In fact the two swaps then reduce to no crossing or one crossing with additional permutations at one station. The blank remains uniform in D under every permutation.

Otherwise two distinct slots move at each station. In the contraction at A put $j=P^{-1}i$. The outgoing pair must contain L. If the second label is a colour, summing over D gives zero at fixed colours. For L and vacancy the D sum excludes just one additional slot $j$. What remains is $-C(T,i,j)$ when L is at $i$, and the same value for the opposite order. For L and D the coefficient is $+C(T,i,j)$. B in the reversed calculation has the same signs as A. The vacancy case gives two orders and the D case gives two orders for each of the charged and neutral patterns. Each term has a factor $1/9$ from the blanks. All six products agree. With $\Pi$ the signed permutation on the four-stock words, the surviving factor is
$$
 (6/9)(a^\top\Pi(P)v)(v^\top\Pi(Q)a).
$$
This holds before summing the permutations. The [label test](test_weak_revisit.py) enumerates intermediate mouth labels on each side on 95,040 configurations. It checks the signed flux separately, including the cancellation of colour terms. It keeps both a vanishing transposition (8,4) and a positive one (8,3). For the nonzero amplitude, half comes with first write zero and half with first write +3. Retaining a copy of that first write would halve the transfer probability.

## Clock and readout

In each comparison superpose two delays of equal total duration. Let $A$ be the amplitude with $s=1$ and spare duration $\Delta$, $B$ the amplitude with $s=1+\Delta$. Compare the two signs X and Y on separate samples. Conditional on the common terminal flag the mean complex sign is $2\bar A B/(|A|^2+|B|^2)$. Keep the failed preparations, refused flags and both sign counts. The argument in each local comparison is $\arg[f(1+\Delta)/f(1)]+K_b\Delta$. In the pair it is twice that first argument plus $(K_c+K_b)\Delta$. Subtract the two local readings from the pair to get
$$
 (K_c-K_b)\Delta\pmod{2\pi}.
$$
The calibration does not use either eigenvalue. The dimer clock records a sine sign over one of a hundred equal increments on its rising arc. Bound the initial difference by $[-30,30]$ from thirty projectors. The short comparison determines the phase branch, the long comparison narrows it. The long data alone admit multiple branches. Keeping a private copy of the delay destroys the sign contrast and the inverse refuses the data.

| Internal gain | Gap from short delay near .1 | Joint interval adding delay near 5 |
|---|---:|---:|
| 1 | 1.69692–1.71526 | 1.705647–1.705957 |
| 1/2 | .83698–.87675 | .852578–.853265 |

The gain control changes the internal exchange rate, including residual waits, at the same dimer exposure. The unit-gain result contains the independently calculated $4.469746676-(5-\sqrt5)$. For $s=1$ the pair probability before timing interference is .000006224 per prepared copy. At $s=6$ it is .00002011. These tiny probabilities concern the chosen terminal columns. The [continuous release](WEAK_UNWATCHED.md) addresses a different question.

Use $2^{52}$ simulated attempts per bank. For each sign mean on $n$ copies take a radius $\sqrt{2\log(2048/.01)/n}+10^{-9}$. Conditional on a nonzero acceptance count this applies to either sign measurement. The numerical margin includes rounding the sampling probabilities to at least eleven places. Bound the angular error by the arcsine of the joint radius divided by the observed modulus. Reject a disc containing zero. Combine the two local errors and the pair error, retaining every wrap consistent with both dimer endpoints and the earlier interval. A union bound over the 42 means gives at least 99% simultaneous counting coverage for the declared simulation.

The phase that prepares the blank may cost work. This comparison measures a subsequent energy difference, leaving the cost of the launch outside the result. A constant price per stock contributes equally to both delay arms of every experiment because the count in each exposed preparation is unchanged across them. Hence this reading cannot by itself determine an absolute electron rest energy.

~~~sh
p=model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge
python -B -W error -m "$p.weak_revisit"
python -B -m pytest -q -p no:cacheprovider -W error -o consider_namespace_packages=true --pyargs "$p.test_weak_revisit"
~~~
