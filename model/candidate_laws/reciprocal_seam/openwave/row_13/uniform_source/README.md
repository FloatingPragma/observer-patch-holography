# Nine observers distinguish one joint signal from independent fragments

Two preparations occupy the same ten sites. The exterior probe sits at 7 for the neutral core and 9 for the positive core. A fixed reader recovers the three groups on either release. Its summed signal is at least **7.490616 neutral and 7.578741 positive** after every allowed wait. A mixture of independent fragments across any proper split of the nine core sites gives at most **7**.

This test distinguishes independent fragments by comparing records. Spatially distant observers can share a coherent preparation. The [release work](../uniform_release/readings.json) and the independent [neutral](../neutral_floor/readings.json) and [positive](../charged_floor/readings.json) placement tests address separation with the measured pair products held fixed.

[Protocol](DESIGN.md) · [Native replays and bounds](measure.py) · [Measurements](readings.json) · [Finite inequalities](Nine.lean)

## Who sends what

Start with the [two services](../weak_partner_binding/README.md) on 0–4 and 9–37, doubles initially at 0 and 9 and the prepared singlet of six colour tips. On fresh copies compare idle, the cyclic permutation of the weak stocks at 0, 4, 9 and its square. Each turn swaps 4 with 9, then 0 with 4. Every transposition follows the common tree and restores its intervening stocks. The third turn returns all electric readings and collars.

A commissioned three-arm detector combines the turns with coefficients $1,z^k,z^{2k}$ divided by three, where $z^2+z+1=0$ and $k=0,1,2$. At either probe value the three possible minority locations start with amplitudes proportional to $1,-1,0$. Thus port zero cancels. The two other ports each have probability one half. In each, a cyclic shift multiplies the coefficient by a third root of unity, making the three probabilities equal. The replay checks all four collar records and all 48 colour words in integer arithmetic over $a+bz$. Repeating the comparison before release distinguishes the two phase choices with certainty. Use port one, then the [three local alternating projections](../../row_12/three_regions/README.md). These succeed together with probability 1/27. The probability of one selected probe value and all heralds is **1/108** given the two services and prepared tips. The source, coherent apparatus and charge reference are supplied.

Deliver each intact word by whole exchanges. The receiver settings are fixed before choosing either probe value. The two programmes differ in where 7 and 9 occur. The table lists the selected probe class for each. The [field programme](../uniform_release/DESIGN.md) checks both classes on both receivers. The reported exchange counts here concern only delivery, excluding preparation, residual suppression and terminal comparisons.

| Core | Three groups recovered by the detector | Probe | Delivery exchanges |
| --- | --- | ---: | ---: |
| Neutral | (6,20,9), (10,11,36), (37,39,78) | 7 | 86 |
| Positive | (6,20,7), (10,11,36), (37,39,78) | 9 | 79 |

The enrolled graph and native Collider columns give 3,888 surviving words per collar and probe value. Each of 27 weak position triples and three minority assignments occurs with 48 colour words. The arms share a single field displacement for each of those 81 assignments. The two reduced energies and detector readings refer to the same distribution.

Each owner adds the outward readings, with every neighbour using the opposite sign. In units of $e/3$, a weak upper beside its two colours gives +2 and a lower gives −1. The neutral core returns one +2 and two −1 values, the positive core two +2 and one −1. Each has all three orderings equally often. Every enclosing cut through the empty exterior has that same total, or zero when it includes the probe. The 45 pair products of the ten local sums on matched copies supply the following means, in squared raw units. A circulation changes none of these divergences.

| Pairs | Count | Neutral | Positive |
| --- | ---: | ---: | ---: |
| Same triple | 9 | −1 | −1/3 |
| Different triples | 27 | −1/9 | 0 |
| One endpoint at the probe | 9 | 0 | −1 |

## Fixed comparisons after release

Each participant records n additional field comparisons under the continuing c3 convention. Ordinary primary contacts on the occupied singles and vacant exterior are quiet. There are no intervening driven exchanges during this wait. At the terminal appointment each of the 45 pairs compares idle to a whole exchange along its lexicographically first shortest enrolled path. All intermediate stocks return. Use pointer phases 0 and π/2 on matched copies and record the final material word and pointer sign. For every word take the length of the vector of plus-minus probability differences at the two phases. Use joint probabilities within the selected preparation. Sum the lengths over outputs with one colour and one weak label to get X, and over opposite weak labels to get Y, using only the nine core sites for the sums.

The [two-angle bound](../persistent_comparison/README.md) applies to the c4 bracket with action unit 18, a displaced common c5 vacuum and residual conserved norm at most 1/20 raw per assignment about its gradient. The [delivered preparations](../uniform_release/readings.json) both have this norm below 0.00175. Phases can depend on the word and wait provided they repeat across copies. A recorded route or a random relative phase can erase a signal. The replay bounds the damping for each actual detector path by exact transverse moments, then rounds the lower bounds down. These are finite model predictions. An experiment estimating the lengths would also require simultaneous sampling errors and controls for false positives from taking lengths.

| Guaranteed lower bound | Neutral | Positive |
| --- | ---: | ---: |
| Each of nine within-group colour–weak signals | 0.609089 | 0.633459 |
| X | 5.691434 | 5.820170 |
| Y | 1.799182 | 1.758570 |
| X + Y, rounded after adding | 7.490616 | 7.578741 |
| Y conditional on any single weak placement | 1.740526 | 1.671454 |

Every colour–weak comparison outside the three triangles gives exactly zero. Exchanging those labels would violate the measured one-weak-per-triple condition or change the selected probe. This lets the neighbours recover the triples without delivery labels. Copying the minority **region** before the comparison preserves the electric readings but gives $X+Y\le6$. Recording its exact site gives at most four. Copying every label gives zero.

## Why independent fragments cannot score above seven

Work in a fixed probe class with the measured sharp constraints of one weak per triple and one minority in all. Allow any mixture whose components factor across some proper partition of the core into two nonempty parts. The split may vary between components. It suffices that inside each component the opening label probabilities across the split are independent. Unmeasured fields may retain further records. All components respect the sharp count constraints because violations have total probability zero.

1. In a product distribution the two sides' contributions to a fixed count are each fixed. Otherwise a recombination of two supported side outcomes would violate the total. Apply this to each weak count and to the minority count.
2. At any word there are six eligible weak–colour exchanges, two at each weak site. The only other eligible exchanges link the minority to the other two weak sites. These eight links form a tree on the nine sites. Any proper split cuts at least one link. Swapping across it changes a fixed side count. Hence each supported word has at most seven supported exchanged neighbours. The replay checks all 255 unordered splits on all 81 assignments per probe class.
3. For words of component probabilities $p,q$, the resolved length for each direction is at most $\sqrt{pq}$ by Cauchy, since exchange is unitary. The two directions together give at most $p+q$. Adding over unordered contacts counts each word at most seven times. The triangle inequality carries the ceiling through mixtures. [Lean checks](Nine.lean) cover fixed counts, the eight-link split bound, the pointer inequality and summation over directed contacts and mixtures.

Without a split the same argument gives eight. The two scores therefore require at least 49.0616% and 57.8741% weight outside the independent class in any such decomposition. The witness alone excludes neither coherent separated fragments nor preparations changing their pair products on breakup. The assignment of particular physical flavours needs additional evidence.

The [inventory control](ROBUST.md) keeps the independent-fragment ceiling at seven even with failed occupancy trials when every attempt stays in the denominator.

## Replay

Use the observations directory of release 20261203-electric-seams-v1. The Level 1 manifest SHA-256 is af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3. The receipt includes sphere and Collider hashes. Run from the repository root with the Collider alongside it.

    .venv/bin/python -B -m model.candidate_laws.reciprocal_seam.openwave.row_13.uniform_source.measure --archive "$OBSERVATIONS"
    cd Lean
    lake env lean -j1 -DwarningAsError=true ../model/candidate_laws/reciprocal_seam/openwave/row_13/uniform_source/Nine.lean
