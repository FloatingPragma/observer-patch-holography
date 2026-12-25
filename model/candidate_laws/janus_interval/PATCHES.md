# Can two disjoint groups find the same releases?

**Both groups identified all 171 reserved preparations on 80 homes.** Each group received only angular readings from its own forty authors. This test extends the [location experiment](LOCATION.md) to two simultaneous releases. Each release sets one product at launch. Its address supplies a preparation label on the public chart. A durable particle and a physical location remain open.

[Janus Interval](README.md) is a proposed relative of Janus, the reference law. The final law is open.

## 2a · Choose the patches from the question

Can a patch distinguish the same preparations as all observers together? Ask first whether two preparations induce different probability laws on the available readings. This calculation chooses the membership of the patches before the [new runs](PATCH_PLAN.md).

Let $x$ denote the launch bits. Let $A$ map them to the list of short responses in the chosen patch and positions. The field equation makes $A$ binary linear. The law of the two turn indicators depends only on this list. Conversely the two conditional turn distributions differ. With all other positions marginalized, a difference at even one position gives different distributions. Thus two preparations have the same angular law exactly when their difference is in the kernel of $A$.

Compute the rank of the map and the minimum number of nonzero entries in a nonzero kernel element. The [calculation](test_patches.py) eliminates the columns, enumerates the resulting kernel and checks equality of the subspaces themselves.

| Authors | Positions | Rank | Smallest invisible difference |
| --- | ---: | ---: | ---: |
| All 80 | 1 | 68 | 20 |
| Either original patch | 1 through 11 | 65 | 5 |
| Either changed patch | 1 through 9 | 68 | 20 |

The original patches are the two disjoint sets within five contacts of 0 and 78. Exchange home 29 in the second set for home 40 in the first. Both groups remain connected. Now the two kernels equal the full kernel of $L$. Without any exchange each patch loses three additional bits, even at the last reading. One exchange suffices on this chart.

For distinct launches of weight at most $k$ the difference has weight at most $2k$. Conversely any nonzero invisible difference of weight at most $2k$ can be split into two such launches. Thus the original groups can distinguish all preparations up to two marks in distribution, and the changed groups up to nine. This threshold concerns distinguishability given the distributions. A single realization can be ambiguous below it.

**Sharp control.** The nonzero positions of one smallest invisible difference on the full sphere are

~~~text
21 23 26 27 28 31 33 35 36 39
42 43 44 47 49 51 52 55 64 67
~~~

Use the two lines as distinct ten-mark preparations with matched draws. The product difference is constant across the book since $L$ kills it and the initial pair of columns agrees. All short and long choices therefore coincide. The launches only reverse poles. Induction gives identical signed directions even at the intermediate comparisons. The two complete settlements at seed 14807000 check this equality. Their sign records differ.

## 2b · Reserve the other group's later readings

Give each group the order of its members, the chart and the preparation menu. Use the first nine pairs of straight or oblique indicators at each member. Retain every possible starting choice with zero, one or two marks. The [reader](patches.py) compares 3,241 hypotheses without receiving the launch products. It takes the highest likelihood under the [two-turn rule](LOCATION.md#2a--what-the-readers-see). Ties within $10^{-10}$ bits abstain. It receives no information about the order or frequencies of the preparations.

For either group the 3,241 response lists are distinct. Sum the [likelihood error bounds](LOCATION.md#why-the-larger-panel-is-easier) over rivals. The largest sum over true hypotheses for either reader is below 0.00629, including the tie tolerance. The chance of either reader failing on a trial is therefore below 0.01258 under independent ideal draws, without assuming independence between readers. This is a calculation with the prescribed menu. It does not extend to unrestricted launches.

From its selected preparation, each group predicts the other group's local short or long choices at positions ten and eleven. Compare against the choices inferred at those homes from their own earlier product and three direct arrivals. The [receipt](patches.json) gives the result. A plus sign marks a correct identification by a group, an x a wrong one and a dash an abstention.

| Launch | Trials | Both correct | Wrong or tied | Predictions across groups | Misses |
| --- | ---: | ---: | ---: | ---: | ---: |
| Empty | 1 | 1 | 0 | 160 | 0 |
| Single | 80 | 80 | 0 | 12,800 | 0 |
| Pair | 90 | 90 | 0 | 14,400 | 0 |

Only the classification uses noisy angles. Once the launch is identified, the later choices follow from a deterministic recurrence. The 160 comparisons per trial share that identification. The individual random directions remain unpredictable. The bound covers all 3,160 pairs. The 90 pair trials cover 89 distinct pairs. Homes 0 and 1 are consecutive addresses and also the first chosen pair at distance two. The plan therefore includes them twice, with separate draws at seeds 14806081 and 14806161.
