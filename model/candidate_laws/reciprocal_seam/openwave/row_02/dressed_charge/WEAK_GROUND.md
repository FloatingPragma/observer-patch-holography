# Must A pay extra for both inputs on the lower line?

**A can recover both inputs at 4.469746676 without increasing the mean work of the ordinary vacancy preparation.** A coherent rotation on two disjoint occupied pairs slightly reduces it. The original phase at 2 and 6 costs another 0.48053 exchange units per attempted delivery. It is also about ten thousand times more effective on the weaker input. The two-hole check itself has a strictly positive cost, even allowing different blanks in the same inventory.

[Calculation and counters](weak_ground.py) · [Raw-label and time-evolution checks](test_weak_ground.py) · [Inventory and the two candidate lines](WEAK_INVENTORY.md) · [Two-rail source](WEAK_RAIL.md)

## Which work is measured?

Use replicas of booking 79044661257994 on `20261203-electric-seams-v1/level202-r7904`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. R = 1553752691 sends L and a vacancy to 0 and 9 at A = 1553752664 through H = 1553752688. Keep setting 00, with the [nineteen booked exchanges](WEAK_RAIL.md#two-paths-with-equal-exterior-records), zero net field work and identical signed writes on both input orders. The archive supplies the contacts. The coherent inputs, gates, shutters, line tests and counts here are supplied replica comparisons.

Measure A's mean internal exchange price $K=\sum_{ij}(I-S_{ij})/2$ at each stop on fresh copies. Select one of the thirty internal edges uniformly, compare its full exchange with parking and score 30 for odd, zero otherwise. The unit is the odd dimer at unit gain. Keep other services, repairs and field steps parked. Deduct the initial mean and include every refused attempt with the price at refusal. This measures the change in A's exchange energy. The controller, R's filter and resetting the apparatus have separate costs.

Begin with [the neutral colour wedge](WEAK_INVENTORY.md#which-preparation-changes), one D uniform on the other nine positions. Its price is $e_0=5-\sqrt5$. Write $P$ for the joint vacancy of 0 and 9. A coherently writes a single flag for $P$ and retains both outcomes. The acceptance probability is $p=0.34504859$. Accepted blanks read 4.70411791, blocked blanks 3.78608174. For the unnormalized components $v=Pb$ and $u=(I-P)b$ of the ground column $b$,

$$
\langle v,(K-e_0)v\rangle=\langle u,(K-e_0)u\rangle
=-\operatorname{Re}\langle v,Ku\rangle=0.66945840.
$$

Recording the flag removes precisely this cross term twice. Uncomputing the flag before acting restores the original price but loses the sharp admission record. On accepted copies the phase at 2 and 6 flips the sign of a negative stock, necessarily D. Erase the condition coherently. The new price is 6.09675748. Leaving a private orthogonal copy of that condition instead gives the midpoint between 6.09675748 and 4.70411791, by averaging the two signs.

## Moving occupied stocks

Keep the same ground blank, vacancy check, untouched blocked branch and insertion. On accepted copies apply a single layer on the directed edges $(1,7)$ and $(5,4)$. On each, operate only if the two entries are D and a colour in either order. The operation has no access to the input at R. It treats all three colours alike.

In order D first, D second, the real two-by-two matrix has first column $(1599,80)/1601$ and second column $(-80,1599)/1601$. Use $z=(1599+80i)/1601=e^{i\theta}$. Apply $i$ on the second arrangement, expose the pair to its exchange for $2\theta$, then apply $z$ on the active pair and remove the first phase. The middle operation is $\bar z(\cos\theta\, I+i\sin\theta\, S)$. The active flag is invariant under it and can be erased. The calculation includes the exterior sign when sorting the colour positions. The tests move the individually labelled stocks without any sign at the contact.

The settings were explored on the model. The first phase lifts A's mean to 5.07866382. The partial exchange gives 5.06457851. The final correction brings it to 4.70359527. The device must be able to lend energy during the pulse. There is a **net decrease** of 0.00052264 per accepted blank. Every vacancy position is preserved. The insertion adds the same 1.45404670 on any input for all three preparations. Indeed only edges meeting the filled slot change their odd mean. An edge to a vacant neighbour gains $1/2$ and one to an occupied neighbour stays at $1/2$. Slots 0 and 9 are nonadjacent, so these edges do not mix the input orders.

| Blank | Price on acceptance | Price after insertion | Mean change per attempt through insertion |
| --- | ---: | ---: | ---: |
| Ordinary | 4.704118 | 6.158165 | 1.84059–1.84068 |
| Phase at 2 and 6 | 6.096757 | 7.550804 | 2.32111–2.32121 |
| Occupied pairs | 4.703595 | 6.157642 | 1.84041–1.84050 |

The last column comes from independent odd tests before the line selection, using unattenuated inputs. It includes the blocked copies. The occupied-pair prescription saves work **per attempt**. Paying for repeated failures makes this a poor source per successful qubit.

## Two limits on cheaper preparations

**Sharp holes cost energy.** Allow arbitrary coherent blank amplitudes with one alternating RGB triple and one D, including arbitrary private references. Keep both flag outcomes in that inventory with the announced vacancy condition true on each branch. Starting in the ground space, the mean price increase is strictly greater than

$$
3.98p+3.55(1-p)-(5-\sqrt5).
$$

It exceeds 0.9344 for this acceptance. Here 3.98 and 3.55 bound the bottom of the vacancy and blocked compressions. The bound also excludes a stationary ground blank with guaranteed admission. Waiting on the given ground blank before the single check only adds a common phase.

To check the bounds use the 1,980 signed columns with D as the fourth mark. The [rail turn and the product of the half-turn with inversion](weak_interchange.py) are commuting involutions preserving the vacancy predicate. For their four sign choices take one nonzero orbit sum per orbit. The code checks orthogonality and the complete dimensions 1,980, 840 and 1,140. On each basis $B$ it counts negative directions of $B^T(2yK-xI)B$ by [integer congruence](WEAK_INVENTORY.md#count-the-whole-spectrum-near-the-threshold). For the three cuts $x/y=6,199/25,71/10$ the totals are 3, 0, 0. Strict diagonal dominance excludes equality. Rounding enters only in choosing the trial congruence. Three rotated ground columns have the exact eigenvalue $5-\sqrt5$ and a nonzero minor modulo 11 under $\sqrt5\mapsto4$.

**A change of phase alone cannot do this for free.** Freeze the ordinary accepted word probabilities, including their total $p$. Allow any new phases, mixtures or entanglement with an unread meter preserving these probabilities. For the unnormalized resulting density $\rho$, the extra exchange work satisfies

$$
\operatorname{tr}(K\rho)-\langle v,Kv\rangle
\ \ge\ \tfrac12\operatorname{tr}[(I-|v\rangle\langle v|/p)\rho]
\ \ge\ \tfrac12 r_- .
$$

Here $r_-$ is the probability per initial attempt for the normalized rail difference to pass the lower line. Restrict $K$ to the 560 words on which $v$ is nonzero and subtract the diagonal $(Kv)_i/v_i$. The two terms in the price difference lose equal amounts. The resulting operator annihilates $v$. Its remaining eigenvalues exceed $1/2$. The replay multiplies the operator by 128, rounds each diagonal **down** using $2.236067<\sqrt5<2.236068$ and counts exactly one negative direction after subtracting 64. Finally the insertion and lower-line test are a contraction that [kills the original difference](WEAK_INVENTORY.md#two-lower-prices-and-one-pair-of-copies). Thus no operation preserving every accepted word probability and paying zero extra mean work can pass both inputs. One occupied-pair layer suffices when changes of those probabilities are allowed. This is a distinction between the two specified classes. It makes no claim of minimum gate count.

## Which price does the observer recover?

Select the angular four, even antipodal inversion and a broad price band below 4.985. Separate the all-pairs exchange reports $C=40$ and $33$, retaining both placement copies at 33. These ideal selectors are apparatus assumptions. The [inventory count](WEAK_INVENTORY.md#count-the-whole-spectrum-near-the-threshold) leaves just one stationary price in each group. They commute with the subsequent free exposure. The rotation exchanging the two admission ports also exchanges the directed pairs. The sum and difference therefore diagonalize the acceptance matrix. In this order the unattenuated probabilities, including the vacancy cost, are

| Blank | $C=40$ | $C=33$ |
| --- | --- | --- |
| Ordinary | .000262915, 0 | .010374095, .010815740 |
| Phase | .000420211, .003165100 | .003093430, .002474212 |
| Occupied pairs | .000263483, .00000004184 | .010404264, .010839929 |

A measures the odd mean on every nonempty selected bank. On separate occupied-pair sum inputs A compares a quarter exposure with parking. The plus probability is $(1+\cos(k/4))/2$, monotone on the selected band. Inversion gives **4.46936–4.47000** and **4.97573–4.97583**. Halving the gain only during that exposure gives 2.23432–2.23540 and 2.48781–2.48798 against the unchanged unit dimer. A direct exponential on the labelled-placement space checks the phase prediction. The lower line lies about 1.705815 units above the resting blank, the upper 2.211852. Neither difference is obtained by subtracting a preparation pulse from the other line.

On separate entangled inputs use the [same two current analysers](WEAK_INVENTORY.md#read-the-charge-without-distinguishing-the-double). For 40 attenuate the sum amplitude at R by $1/80$ before sending, preserving the difference. Keep filter refusals. For 33 send both without attenuation. Arrival precedes independent setting choices. The simulated CHSH intervals are 2.489–2.580 and 2.7707–2.7710. Copying R's input rail before attenuation gives upper limits 1.273 and 1.357. Halving the probe gain gives 1.301 and −1.383 as upper limits. These controls distinguish the recovery from an increase in charge counts.

Each simulated bank uses $2^{44}$ attempts, seed 79044661258239. The calculation draws aggregate counts. With $L=\log(1024/.01)$ use $\sqrt{L/(2n)}+10^{-11}$ on each binary frequency at its observed sample size. For an unconditional acceptance count $a$ use the inverted Bernstein radius $(4L+\sqrt{2aL})/2^{44}+10^{-14}$. Propagate the vacancy frequency through both complementary costs together. Fewer than 512 bounds give simultaneous counting coverage of at least 99% under the stated instruments. No apparatus error or controller efficiency is inferred. The readings distinguish two stationary exchange prices. They leave the absolute energy per conserved load, spontaneous formation without the sharp vacancy protocol and a free electron identification open.

~~~sh
python -B -W error -m model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge.weak_ground
python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true model/candidate_laws/reciprocal_seam/openwave/row_02/dressed_charge/test_weak_ground.py
~~~
