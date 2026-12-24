# Can the wave on a rim predict a change inside?

[Hinge Votes](README.md) · [Plan](RIM_PLAN.md) · [Decoder](rim.py) · [Survey](rim_trial.py) · [Records](rim.json) · [Checks](test_rim.py)

**On Level 2 the rim five contacts from each home can recover all corner marks that home reads through version five. One entire receiver can give a false report.** Each reader uses only the unsigned wave on its second and third receptions. The same comparisons predict the first variation of the central journal entropy for every change of probabilities at the fixed reference below. They can miss a finite change of $\ln 2$.

This is a classical comparison on the [native Hinge Votes receiver](INTERFACE.md). A contact count supplies the chart radius. Proper distance, area, volume and time remain open. The final law remains open.

## 1 · What survives rounding?

On a received side, order the three incoming words with the emitting slot first. If the receiver's slot is $j$, read rows $j+1,j,j+2$ modulo three. Take absolute values and round each to the nearest multiple of $2^{-b}$ with halves up. The gain is fixed. The first reception has local version zero. Withhold it, all copied reports, all hands, the signs of the waves, the preparation and the repair tree.

At the sender let $q_i$ be its three launch magnitudes and $c_k$ the opposite corner across side $k$. Each magnitude is two or three. With incoming signs $\beta_k$, the first external words are $x_{ik}=\beta_k q_i$, except that $i=k+2$ gives $\beta_k c_k$. The retained pair is $(-q_{i+1},q_{i-1})$. Thus

$$
s=\frac{4\sum q_i^2+\sum c_k^2}{5\sum q_i^2},
\qquad
Z_i=\frac{2(\sum_k x_{ik}+s(q_{i-1}-q_{i+1}))}{3+2s^2}.
$$

Let brackets denote the [128-bit fractional rounding](journal.py) at the send. At the second reception the column is $-\beta_0([Z_i]-x_{i0})$. The retained pair becomes $(q_i-[sZ_{i+1}],q_i+[sZ_{i-1}])$. The [local check](test_rim.py) compares both with the journal on all $2^6\cdot 2^3=512$ inputs.

At four fractional bits there are 419 distinct unsigned triples. Each fixes **all six magnitudes**. Every component lies more than $1/400$ of a bin away from a rounding boundary. At three bits twelve triples admit different magnitudes. On the contact from 1 to 12, slot two of 12, two full releases with marks $(103,160)$ and $(42,43)$ and different signings give $(10,13,10)$ at three bits. Four bits give $(20,26,20)$ and $(19,26,19)$. Unknown gain can confuse uniform launches of two and three.

For the third reception apply the same reflection to the retained pair and the three replies. Start the list of positions at zero with $q_0,q_1,q_2,c_0,c_1,c_2$. Append the two new opposite corners from each neighbour in turn, starting its cycle with the side back to the sender. The other six incoming signs are free in the enumeration. Opposite signs on the shared sides are fixed. The calculation rounds each send before transfer.

| Allowed list | Fractional bits on second and third receptions | Cases | Distinct pairs of triples |
|---|---|---:|---:|
| All lists | 4 and 18 | 2,097,152 | 1,623,540 |
| Two sixfold marks on the sphere | 4 and 10 | 55,808 | 27,786 |

The second enumeration is a superset. Among the 960 oriented contacts, 780 have no repeated corner. The others have one repeat, at $(7,8)$, $(6,11)$ or $(9,10)$, sixty times each. Keep all lists with at most two threes and those with three threes including a repeated pair. Both enumerations give the same rule. A tie between distinct lists differs only at positions 8 and 11. Discard both. **The other slots at this same receiver cover both discarded locations** on every chart position. Thus its three columns together give the entire local list of distinct corners, 17 or 18. No tolerance beyond the specified rounding is assumed for the third reception.

## 2a · What the rim can read

For centre $h$ and width $R$ supply the addresses at exactly $R$ contacts and the slot correspondence. Compare after settlement, with no promise about the time to exchange the reports. The target is the set of marks in the complete prefix at $h$ through version $R$. By [locality](WEIGHTS.md) these are all corners incident to the homes within $R+1$ contacts. Call the latter homes $B^+$. Pool the recovered bits only at the rim addresses. Test the unsigned wave alone first. In a separate preparation announce $Q=12$ in the [launch square](STOCK.md), so only two sixfold corners can carry marks. Fivefold bits are then known zeros.

| Width | Complete centres from second reception | From second and third | Second at $Q=12$ | Both at $Q=12$ |
|---|---:|---:|---:|---:|
| 5 | 260 | 320 | 320 | 320 |
| 6 | 0 | 260 | 0 | 320 |
| 7 | 0 | 0 | 0 | 0 |

Counts use coverage alone. In particular an uncovered bit stays unreported even if the sector could sometimes decide it. At centre 15 compare $(102,160)$ with $(159,160)$ on one signing. At widths five, six and seven the first difference in the signed wave **after launch** is at local version one, two and three respectively. With width seven the two readings fail even before taking absolute values. The respective numbers of compatible exterior masks at the centre are 87 and 3,741.

### One false receiver

Count a home once per corner, regardless of how many slots cover it. At width five with both readings every visible corner has at least three reporters. Accept a unique bit supported by at least two distinct addresses. One faulty home can lie on every bit or abstain. Honest addresses still give the unique answer. This protects the reports **after** delivery with authenticated addresses and the fixed chart. A fault in the repair can already have propagated to several homes.

At $Q=12$ the minimum number of receiver reports that must change to change a visible mask is three at 300 centres and four at twenty centres. The coverage gives a lower bound. For equality take a least covered eligible corner, plus two eligible corners outside both the target and every local list. The [chart check](test_rim.py) verifies their availability at every centre. Hold one exterior mark fixed and move the other to the chosen corner at fixed signing. All receivers outside its support have identical inputs. At centre zero the two releases $(18,20)$ and $(19,20)$ change exactly homes 22, 25 and 31. Substituting two of those reports puts the answer one error from the other release. Two arbitrary false homes cannot always be corrected.

## 2b · Which entropy changes follow?

Fix the [fair reference](WEIGHTS.md) at $Q=12$. Among the 150 eligible corners let $u$ count those outside the visible set. Let $m$ count visible marks. Each legal complete prefix has $2^{320-|B^+|}\binom u{2-m}$ completions. Its probability under the reference prefix law $p_*$ is proportional to this count. With $p$ any other prefix law on that support, subtract the entropy at the reference. Writing $\Delta$ for changes from that reference gives

$$
\Delta S
=\ln\frac{u-1}{2}\,\Delta\mathbb E[m]
+\ln\frac{2u}{u-1}\,\Delta\Pr(m=2)
-D(p\Vert p_*).
$$

Indeed $-\Delta\mathbb E\ln p_*$ gives the two displayed coefficients by taking the three ratios of binomial counts to $\binom u2$. The remaining term is minus the relative entropy. Its first derivative vanishes at the positive reference along every differentiable change on this support. Consequently the rim at width five or six predicts the **entire first variation** from a mean and a coincidence rate over repeated releases. The prediction includes changes to the signing distribution. A sum of separate early readings alone fails on the [four-placement change](CROSS.md).

At fixed signing the visible mask and the whole central prefix determine each other. The entropy of the recovered mask then gives the finite prefix entropy too. The [survey](rim_trial.py) checks equality of these partitions on eight placements for all 640 centre and width choices. With a fixed independent distribution of signings the extra entropy is constant. Without that condition take marks $(14,56)$ and reverse the three opening sides at home 15 together. The changed signing gives a different central first page while **all** records through the third reception at distance at least five agree. Switching from one preparation to the equal mixture raises the central entropy by $\ln 2$ invisibly to these readers. This is a finite ambiguity away from the full reference.

The experiment establishes a prediction for the entropy of the specified classical journal. A relation between this count and independently measured proper area at fixed proper volume, a signed stress source and a gravitational response are still missing.

## Replay

The [survey receipt](rim.json) identifies the chart and hashes each full settled book collection. It covers ordinary openings 14171100 and 14171101 and eight controlled masks at the signing from 14171102. These seeds select examples. The uniform reference comes from counting, independently of the generator. Predictions use only the readings specified above. The separate [replay](kernel.py) checks the first three groups. Incident homes check the inferred magnitudes and each central book checks the coverage and residual count.

~~~sh
python -m model.candidate_laws.hinge_votes.rim_trial
python -m pytest -q model/candidate_laws/hinge_votes/test_rim.py
~~~
