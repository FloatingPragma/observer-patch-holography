# A two-source direction reading on the same aperture

Observer 0 and inner observer I each pay one grant on a separate copy of the same cleared setting. The two exterior observers J and K report which of their numbered doors issued the payment into the collector. **The balance of those exits changes with the measured history at 0, even after each source’s transmitted traffic is normalized separately.** This also gives an independent reading of the previously counted exterior capacity on a specified family of preparations.

### What the observers recorded

I is one of 7, 33 or 65. In 0’s cyclic door order, J comes after I, and K after J. For I = 7 this gives J = 65 and K = 33. At either outside observer, label the first and second paying doors after the reciprocal door to 0 by + and −. These are local numbered issue records. The collector is common to all six outlets. Its total alone would return one for every probe.

For each of 54 recurrent settings, each of the four homes separately funded one payment, with one resident grant at every working home. Every internal issue has its matching receipt. The absorbing issue is identified at its payer. A second set of probes followed an uninterrupted six-grant return to each setting, so 0 had actually previously paid the recipient used to group the records. All 216 numbered opening endpoints recurred in those 216 follow-up probes per panel. Each book orders receipts and issues on its owner's credit/debit ordinals. [Opening probes](../books.json.gz) · [Post-cycle probes](../cycles.json.gz) · [Acquisition and local alphabet](../README.md)

| Last paid by 0 | Source 0 exits (J+, J−, K+, K−) | Source I exits (same order) | Fractions at J among exterior exits, 0 / I |
|---|---|---|---|
| I | 7, 6, 2, 2 | 3, 3, 1, 1 | 13/17 and 3/4 |
| J | 0, 1, 7, 6 | 0, 0, 2, 2 | 1/14 and 0 |
| K | 2, 2, 0, 1 | 0, 0, 0, 0 | 4/5 and undefined |
| All equally sampled settings | 9, 9, 9, 9 | 3, 3, 3, 3 | 1/2 and 1/2 |

Each conditional row has 18 settings. The reader prints all four inputs and all six outlets. It also checks held cuts I = 33, 65 and the other three seed/order panels against the same cyclic pattern. These are matched repetitions of this mounting. In the uniform reference each leaf sends 6 of 54 probes to each other leaf, in both directions. After selecting 0’s previous recipient I, I sends 6 of 18 to J and J sends 0 of 18 to I. Reciprocity of ensemble counts depends on the preparation.

### Reading the tilt after accounting for throughput

Set the fraction of settings where 0 last paid outside to $p$. Use equal weights within the 18 inside and 36 outside cases. This is a selection of histories. At $p=2/3$ it recovers the stationary uniform class. For each source divide its four exterior outlet probabilities by its own total exterior transmission probability. Call the resulting distributions $q_0,q_I$. The respective transmission probabilities before division are $(34-15p)/36$ and $(16-12p)/36$. Both are positive on the entire balanced family, including its endpoints.

Take the J+ minus J− share in each distribution, and compare the two sources. Directly from the three rows of counts,

$$
D=(q_0(J+)-q_0(J-))-(q_I(J+)-q_I(J-))
  =\frac{2-3p}{34-15p},\qquad
p=\frac{2-34D}{3-15D}.
$$

This reading decreases strictly with $p$. If the outlet numbers are erased, the two sources' shares at J coincide at **both** $p=1/6$ and $2/3$. Keeping the outlet numbers gives $D=1/21$ in the first case and zero in the second. The total variation distance of the two normalized four-outlet patterns is respectively $1/42$ and zero. One additional measured contrast removes the balanced J/K assumption. Let $i,j,k$ be any probabilities of 0’s previous recipients I, J and K, retaining equal weights within each group. Measure both signed exterior imbalances $A=q_0(J+)-q_0(J-)$ and $B=q_0(K+)-q_0(K-)$. Source I gives zero signed imbalance on each side whenever it transmits. The measured count rows give $A=(i-j)/T$, $B=(j-k)/T$ for $T=17i+14j+5k$. Solving for the three weights gives

$$
T=12/(1-5A-7B), \quad j=[1-(A-B)T]/3, \quad i=j+AT, \quad k=j-BT .
$$

In particular $p=j+k$ is identifiable for an unknown exterior split. When every previous payment went to K, source I never transmits. Observer 0's two exterior imbalances still identify this endpoint.

The independently counted log capacity is $C_{\rm out}=\ln 9-p\ln(3/2)$. Substituting the outlet reading for $p$ predicts that capacity from subsequent probes. At $p=2/3$, $D=0$, $dD/dp=-1/8$, and $dC_{\rm out}/dD=8\ln(3/2)$. This finite link connects two distinct observer readings on the same cuts. [Capacity count and stationary ensemble](../README.md)

### How much can the numbered endpoints reveal?

Three restored copies suffice to determine the entire four-number recurrent setting. Pay 0 and note its exit leaf. On two other copies, pay each of the *other* leaves and retain the two numbered endpoints. The resulting triples distinguish **54 of 54 settings**. The lookup from seed 1477, forward order, also decodes all three other panels. Exhausting the finite choices for a second donor after the first reading bounds any two-probe decoder at 22 of 54 correct settings under equal weights (48 of 54 for 0’s earlier recipient alone). Even the best fixed three donors distinguish only 38 settings. With only final leaf names, all four donors together distinguish 12 classes. These results concern outlet-only probes on restored copies with the same measured starting signature.

**Scope, 2a/2b.** The operational prediction is which outside observer records which numbered absorbing issue. It gives a finite directional response and an exact statistical relation to a record capacity on this preparation. A bearing in radians, separation of the two emitters, proper area at fixed proper volume and deflection by an inferred gravitational source each need a physical calibration or a further measured implication. This panel supplies no standard angle or length. A uniform rescaling of a proposed spatial embedding preserves every outlet statistic above.

Run `python3 -ISB read.py` here. The reader checks the existing signed issues and receipts, reads the final outlet independently from each paying journal, verifies every table, and exhausts the finite decoder comparisons. This is a retrospective reading of existing books.
