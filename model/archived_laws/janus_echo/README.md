# Janus Echo

**Archived on 29 December 2026.** [Level-indexed repair](../../candidate_laws/level_indexed_repair/README.md) is the OPH reference repair law. The results below belong to this experiment on Janus and its stored spheres. See [the archive](../README.md#janus-and-its-experiments).

**Can distant patches recover a sign that nobody copies into their detector?** On the 80-home screen, three disjoint patches recover home 0's first three-sign product on all 64 starts. Each reader uses only new comparisons by its own members. The recurrence of the rule forces this recovery on every legal start, so the 64 starts check the implementation. Two separate patches also read [field phases](CLOCK.md) and predict their next five readings. The signal spreads, misses some homes and has no effect on the verdicts or the version counts.

Janus Echo is an experimental relative of [Janus](../janus/README.md), the reference law. The final law remains open. This comparison concerns a binary field of the records. There is no inferred continuum, proper duration or particle.

[Plan](PLAN.md) · [Rule](law.py) · [Detectors](reader.py) · [Replay](trial.py) · [Counts](results.json) · [Tests](test_echo.py) · [Scorecard](SCORECARD.md)

## 1 · What should a repair preserve?

A preparer could correlate three authors by choosing three fair signs of fixed product, leaving each pair independent. Here **all private draws are independent**. A home compares across its own three gateways. Work backwards from three restrictions.

* Keep the ordinary request, both possible verdicts with their probabilities and the direction retained after each reply. A reversal of the private pole changes both pulse signs together and leaves the verdict fixed.
* Allow an agreement to change the next comparison while keeping each pair of pulses on distinct gateways ordinary, conditional on earlier words. A single binary reading left by three signs can do this. Require one definite product for the three first signs. Conditional on the three verdicts, fair independent pairs then force the uniform distribution on the four sign triples with this product.
* Compare in the cyclic contact order. A common binary function of two consecutive provisional signs that has a fixed product over the cycle and leaves its output fair must multiply them, up to a common sign. On both constant inputs its value must be that fixed product. Fairness fixes the other two values. Use the positive convention, then let each agreement decide the orientation at its gateway.

These restrictions motivate the operation. The two-entry memory, choice to respond to disagreement by reversal and positive convention are design choices. No uniqueness is claimed beyond the indicated class.

### A new word

Keep the native [twelve-port system and comparison](../janus/SPEC.md) and [Exchange delivery](../janus_exchange/law.py). One home writes a word of three Janus replies in gateway order per growing collection. Each reply retains its signed request for the next, including across words. The first word is ordinary. Inputs are indexed as in Janus with the seed increased by $100000r$ at local word index $r$. Only the very first opening direction is used. Questions at later entries remain independent of the earlier readings.

Let $X_h$ denote the product of first signs in home $h$'s last word. After receiving the last words of its neighbours, home $h$ compares $X_h$ with each $X_j$. At contact $i$ to $j$ the target for comparison is the first sign from this gateway **two words back**, reversed on disagreement. When there is only one word use it twice. Compute the three provisional first signs $b_i$ against the fresh private poles. Reverse the pole at $i$ if the provisional first sign at the next gateway differs from the target at $i$. Send the actual signs through the port service and keep the returned verdict. The provisional signs are private. Their calculation uses the same successive directions because a pole reversal preserves the verdict.

The peer supports the service without consulting its own pending reply. It receives the complete word through the relay. The author and peer use the same calibration of ports. Every proper turn preserves the signs by invariance of dot products. The native pulse implementation handles the shared chart. This test does not establish a current in the reconstructed field or compatibility of separate settlements across refinement.

### Settlement and response

A new entry reads only previous entries. Home $h$ at index $r$ receives each neighbour's word at index $r-1$ and newly learned first words. A contact adds only the first copy of each origin after checking agreement. An entry advances the local hand by one count. The first entry that **starts** with every origin receives the last neighbouring words, issues none and ends the book. This uses the equal eccentricities $D=5,11$ of the two supplied graphs, verified for every home. The words are at $0,\ldots,D$ and the final receipts at $D+1$.

Induct on the index. The first words are fixed by local input. A partial book through $r$ knows exactly the origins within $r$ contacts by the shortest path property. Every additional word and received copy is fixed by the previous books. A shortest unfinished book can always advance, and each action removes one of the $n(D+2)$ remaining entries. Thus all allowed assignments of ready homes end with identical journals. The delivery order gives no elapsed duration.

At a home the new first sign at $i$ is $b_i b_{i+1}$ times its target. The provisional signs cancel in the product. Encode a negative product by one and write $z_r$ for the column of all such bits. On the contact adjacency $A$ the observer comparison then obeys, over two elements,

$$
z_{-1}=z_0,\qquad z_{r+1}=z_{r-1}+(I+A)z_r .
$$

Indeed the three comparisons use the home sign three times and each neighbour once. This second difference is reversible on pairs of columns. It conserves the total parity at every entry since every column of $I+A$ has even weight. It is a discrete binary response derived from the orientation rule. No home uses an adjacency matrix to generate its replies.

## 2a and 2b · From independent starts to a withheld sign

Call the true first product of home 0 the source. Each detector sees only its members' selected **own** later words. Hide every delivered copy, including all messages from the source. Each member still used its full book during repair. Count each group once, regardless of how its reports are shared. The chart and the alignment by local entry number are supplied in this experiment.

| Homes | Contact distances | Entries allowed | Words used | Echo | Ignore disagreements | Ordinary poles |
|---:|---|---|---:|---:|---:|---:|
| 20 | 1–2 | 1–2 | 9 | 64 | 35 | 28 |
| 20 | 3–4 | 3–5 | 11 | 64 | 25 | 30 |
| 80 | 1 | 1–8 | 9 | 64 | 29 | 36 |
| 80 | 2–3 | 2–6 | 27 | 64 | 33 | 34 |
| 80 | 4–5 | 4–8 | 37 | 64 | 33 | 36 |

The last three columns count successes in 64 starts per size. The source was positive 30 and 39 times respectively. Both controls predict half. With neighbours always treated as agreeing each later product stays at its own opening value. With ordinary poles each later product is fresh and fair. Neither control reads the source sign. The simultaneous 99 percent Hoeffding radius for ten control fractions is $\sqrt{\ln(2000)/128}<0.244$, assuming independent ideal starts within each size. The seeded runs are reproducible checks. The readers within a screen share a trial.

**Why the forecast works.** Start with rows of the identity at entry zero. The recurrence predicts which opening bits add to each new product. Within each prescribed patch take the rows in [fixed order](PLAN.md) until their span contains the singleton at 0. Multiply the first signs at just the addresses used in that sum. The answer equals the source on every legal start. The checks give a pair of possible starts when the last index is lowered or any one word in the chosen list is dropped. This proves sharpness within each stated window and necessity within each chosen list. Allowing earlier entries can shorten the wait.

**Why a different detector can fail.** For the 20-home sphere, even all own words at distances four and five cannot recover the sign. For 80 homes this holds from distance six outwards. Reverse the opening first pulse pair by reversing the first pole at 0 on the smaller sphere and at homes 0, 4, 8, 12 and 16 on the larger one. The [binary calculation](test_echo.py) verifies that these columns cancel throughout those outer sets. The conditional word law below shows that even reading the separate signs gives identical distributions there. A distant home can still learn the original sign from a copied first report.

**A source change.** On matched draws reverse only home 0's first pole. The recovery tests remain exact with the reversed sign. On the larger screen the numbers of changed field readings at successive entries are 1, 3, 9, 9, 13, 19, 29, 27, 27, 37, 25 and 29. No signal precedes the contact distance. No farthest home has a changed product at any tested entry. All requests, verdicts and version counts remain identical throughout. The test on matched draws is a calculation on the law. It gives no independent measurement of a source changing a rate or a probe trajectory. The linear response to two changes is their binary sum. It supplies no interaction to bind a particle.

## 1 · What the ordinary frequencies leave open

Condition on the requests, initial directions and full verdict histories. In ordinary Janus the first signs remain independent fair signs by the independent orientation of each pole. They give each second sign by multiplying by the verdict. The new cyclic comparison makes the three first signs uniform conditional on their required product. Fresh orientations are independent across homes and words. Given the opening field, the later products are fixed and each compatible word has four equally likely sign choices. Thus a pair of gateways within one new word retains its ordinary law given the prior words, even though the third first sign follows from the first two and the constraint. Extending a fresh single-page probability rule to the entire word would miss this dependence.

### Constrained entropy

Use the [complete journal reference](../janus/MEASUREMENTS.md#a3-on-complete-journals) with the same pole weights, independent fair returned verdicts, the Echo delivery convention and the same fixed openings and requests. Let $U$ use ordinary poles with legal verdicts. For a fixed collection of whole local books or prefixes, count each distinct page once. At each author the visible pages form a prefix. A visible complete word includes its verdicts. The reference gives each legal view probability $2^{-m}U_V$ for $m$ distinct visible pages, because matching each verdict costs an independent fair answer.

The feasible laws on full public journals obey the local product constraints and the service and copy rules. Conditional on legal verdicts the first-sign table under Echo is uniform on the binary linear space cut out by the recurrence, independently of those verdicts. Every opening sign table is equally likely and every successive word has four choices. Restriction to a view projects that space, with equal numbers of preimages. If the projected space has dimension $d$, the Echo view has density $2^{m-d}$ relative to $U_V$ on its support. In bits, every feasible view's divergence from the reference therefore equals its divergence from the Echo view plus $2m-d$. Summing with positive weights including a full view proves unique optimality on the full public records. This calculation supplies the reference, cover and feasibility conditions. It leaves independent physical justification of these choices open.

## Replay

The [independent Collider driver](collider.mjs) implements the orientation and continuation outside the pinned [Janus kernel](https://github.com/muellerberndt/large-defect-collider/tree/760dc06ff4b0fba1fa78df36c6a0481dc302b5aa/docs/kernel). It runs that complete kernel for each batch, checks every contact prefix and verifies that the three neighbouring words arrive. Only the local Python rule runs the Echo scheduler to settlement. The two programs agree on the SHA-256 of every stream of authored pages in [the receipt](results.json). Order is seed, word index, author, then gateway in the Janus byte convention. Each journal hash covers the concatenated binary SHA-256 digests of the ASCII Python representations of the full books. The contact hash covers the row-major neighbour bytes. The local run cycles over three schedules. The tests also compare identical bookings across them.

~~~sh
python -B -m model.candidate_laws.janus_echo.trial
node model/archived_laws/janus_echo/collider.mjs "$LDC/docs/kernel"
python -B -m pytest -q -W error --confcutdir=model/archived_laws model/archived_laws/janus_echo
~~~
