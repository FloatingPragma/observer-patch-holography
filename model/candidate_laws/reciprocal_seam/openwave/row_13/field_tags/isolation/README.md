# Which rearrangements are possible after the openings?

All four sharp alternatives keep **the same ten occupied holders** through an arbitrary sequence of isolated gates on disjoint contacts, even with incoming radiation. With no other changing work, the signed charges also stay fixed. A store can change the assignment on 17–19 for exactly half a unit. The colour comparison needs its own symmetry assumption.

[Replay](audit.py) · [Independent checks](test_audit.py) · [Spectrum](../../radiation_exchange/PROOF.md) · [Parent comparison](../)

## Records and domain

Use the complete Level 1 chart of `20261203-electric-seams-v1`, seed 2026120113. The replay checks the manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. These are calculated comparisons. Keep the supplied signed colour preparation on pairs (33,35), (14,15), (29,31), doubles at 32 and 17, and vacancies elsewhere. The only strict opportunities are 32–70 and 17–19. Each remains available if the other is served first. This assumes both services eventually occur. Relocating the colour at 35 to 34 creates another opportunity. Neither the layout nor the occurrence of service follows from this enumeration.

Either order gives one lower and one upper at each opening. All 16 fine outcomes per order enter, giving each pair of lower positions probability 1/4. Intervening free evolution may leave different radiation and phases. At release all stocks have load zero or one. Actual primary services are then quiet. The free field steps leave the material reports intact at every continuing record count. No requirement to monitor intermediate charges enters. Compare occupancy, outward sums and exchange interference on fresh copies at an appointment. The nine are the occupied holders except 19. This identifies assignments by readings at agreed holders, without assuming a trajectory for indistinguishable stocks.

Test wider alternatives as follows. Each gate may jointly process any matching of enrolled edges. It preserves the local inventory of singles and vacancies on **each edge**, leaves every electric observable off those edges untouched, and commutes strongly with H plus any independent store Hamiltonian. Keep fixed magnetic centre and the registered c4–c5 energy. The store carries no material. Entanglement across gates or edges is allowed. The material assumption excludes a nonlocal relocation of an upper to a vacancy on another edge by simply transferring its load between disconnected supports. Total charge alone would permit that. Free intervals may alternate with such gates. This class is a test of protection, beyond the registered automatic processes.

## Why arbitrary radiation cannot hide a transfer

Write an untouched electric reading as its stationary gradient plus the moving quadratures. Conjugate it by exp(i t H_total) for real t. The gate commutes with every conjugate. This is an algebraic argument using the conservation hypothesis, with no extra physical clock. The independent store drops out. In the c5 oscillator basis each moving term has a strictly positive frequency. There are finitely many distinct frequencies. Take a finite real linear combination of these conjugates that keeps the constant coefficient and kills all sine and cosine terms. Such a combination exists because the constant and the finitely many complex exponentials with distinct nonzero exponents are linearly independent. Equivalently the evaluation rows span their coefficient space. For unbounded readings use the corresponding product of Weyl operators. Their scalar commutators contribute only a common phase. The gate therefore commutes with the stationary gradient on each untouched edge. This works for arbitrary initial radiation, including a radiating opening history.

On a matching, divergence at every endpoint fixes the entire possible change of stationary gradient. On edge a–b the charge sum is conserved. The three single charges −3, 0, 1 including the zero of a vacancy give distinct sums for every unordered pair of numerical charges. Thus the only nonzero change is δ = q_b−q_a. Even a simultaneous coherent operation can have a matrix element only if the proposed change has zero circulation. This is necessary by the gradient argument and sufficient for the gradient consistency check by the complete chart decomposition. It is not a construction of the gate.

In **each** branch the replay checks all 584 nonempty matchings of nonzero changes. Adding edges with zero change cannot relax the test. Only 17–19 survives. The independent test solves the same question with the grounded inverse. At the leaf 19 the incoming oriented gradient on 17–19 is −q₁₉. Moving the lower from 17 to 19 adds 3 there, costing 9/18, and the reverse returns that amount. A controlled bridge exchange paired with the opposite store transition attains it. With no store, the [spectrum theorem](../../radiation_exchange/PROOF.md#exact-separation) rules it out on every occupation, including arbitrary coherent sums. Each reachable assignment with a store is again in the list. Every available upper is enclosed by occupied holders and the bridge just exchanges two singles. This proves closure of the occupancy claim under sequences. The bridge can interchange neutral and positive core readings if the store pays.

## Colour and support controls

Only the three designated colour pairs touch. Whole exchanges on them multiply the common alternating colour vector by −1. More generally allow gates that commute with **independent** simultaneous SU(3) colour rotations at each enrolled pair in their support, with other systems colourless. A lone triplet is irreducible. On two triplets the symmetric six and antisymmetric three are inequivalent irreducibles of multiplicity one. The replay checks the initial exchange eigenvalues and the test verifies the two-dimensional commutant directly. Hence in each occupied block the gate is identity on each active colour representation times an operation on the other registers. The three pair reports remain certain and every cross-pair odd probability remains 1/2. This need not protect relative phases between different charge assignments.

Global covariance alone permits swapping the colours at 14 and 29, even by an operation spanning two disjoint contacts with no local colour constraint. It turns a formerly certain pair odd report into half. A single colour-dependent phase can also damage a pair. A connected alternative can exchange 14 and 29 via 17 with support two, zero net current and no change of inventory. Pair identity and occupied support are different tests.

## First overlapping counterexamples

Now allow one connected gate at a time, conserving the inventory of its whole support. Every connected set through three seams is a tree here. Each possible local inventory permutation determines its seam changes uniquely by the endpoint-side divergence sums across each tree edge. Test all such permutations and reject nonzero curl. Even here the only possible nonzero charge change through width three is the bridge.

* With upper 32, transposing it with the vacancy at 34 through 35 disconnects (33,34,35) from the rest. Width two is sharp.
* With upper 70, no width-two gate can change the occupied set, even along sequences with the bridge accessible. A three-edge gate on 70–32–35–34 moves that upper to 34. The original nine have changed but still form one component. A further single move 34→68 disconnects them. Width three is sharp for sequences. A single gate needs four, attained on the same path extended to 68.

These transpositions exchange only equal-charge endpoints, restore intervening stocks and leave **all** field readings unchanged. Their conditional reversible blocks conserve H exactly. The replay uses a word of whole exchanges to check each net shift. Charging every intermediate booking separately can give nonzero costs. No autonomous execution follows.

From the research root, omit `--archive` without the mounted release.

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_13.field_tags.isolation
.venv/bin/python -B -W error -m "$m.audit" --archive
.venv/bin/python -B -W error -m pytest -p no:cacheprovider -q -o consider_namespace_packages=true --pyargs "$m.test_audit"
~~~
