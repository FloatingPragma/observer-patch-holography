# Can the low visit cost persist with every local reading stationary?

**No. If all the local comparisons below remain unchanged through one sweep, its mean cost exceeds 6 radians.** A cost below 3.482, the [feasible independent comparison](continuous_split.md#a-feasible-stationary-comparison), requires some binary frequency to change by more than .00118. Even a preparation that returns exactly every four counts would have to change **within** those counts to keep a low price.

[Calculation and integer witness](stationary_tag.py) · [Readings](stationary_tag.json) · [Independent tests](test_stationary_tag.py)

## A direct reading on the low release

Use the signed ten and two vacancies on the [twelve-holder guide](protected_split.md#what-the-holders-compare) with parked faces, fixed zero exterior, all electric writes and four continuing counts per sweep. The observer list and priorities come from Level 202 radius 7,904, release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. These are simulated follow-ups. The proof allows all three [neutral sectors](../row_15/companion_shift.md) and arbitrary mixtures or coherences.

At holders 1557806156 and 1557806145 compare the two orders of charges −3 and +1 in thirds. Keep the electric writes with the orders. At a quarter turn the plus port accepts the combination (a−i b)/√2, with a the amplitude for the lower on the left and b the reversed amplitude after matching the writes. Give every other event a fair coin. Use fresh copies. No questions intervene during free motion.

On column 6 of [preparation C](filtered_split.md) the first sweep costs 2.66399 radians. The three positive-rank pairs pass their joint even test with probability above .834 at every stop through count four. Yet the following local frequencies change.

| Binary comparison | Count 2 | Count 3 |
|---|---:|---:|
| Lower first, other charge pairs scored by coin | .463605 | .463605 |
| In-phase plus port | .642803 | .642100 |
| Quarter-turn plus port | .504216 | .514773 |

The observers do not exchange with anyone on this visit. The two orders cost 9/108 and 1/108 on their link. Subtract .5 from both port frequencies and combine them as real and imaginary parts. Multiplication by exp(8i/108) predicts the later readings. Even .0001 absolute error on each reported rate leaves a change above .0103. This example was selected after comparing the parked contacts.

For a stationary control take the normalized identity in the uniform neutral sector, as in the [randomized comparison](../row_15/companion_shift.md#how-much-of-the-duration-price-does-this-measure). Every visit preserves it. The three pair signs pass together with probability 1/5. The same two ports read .5 throughout. Its mean price is 52/27 + (π/4)(34/3−1), above 10.

## What must change on any low preparation?

Call the four pre-visit prices added on the actually evolving copies D. Write H for their sum with every question asked at the initial stop. Both use squared cuts divided by 108 and π/2 times the odd exchange rates. Define δ as the largest absolute change of any one of these binary readings between any two of counts 0 through 4.

* At each link ask for the odd exchange sign, or accept with probability F²/36 on its measured electric cut F.
* For each link classify unequal charges by the electric cut just before the pair in path order and the **unordered** charges. Within each such class choose an arbitrary calibrated direction on the two orders. Use a fair coin on equal charges. Keep the settings fixed between stops.

The second family requires a coherent receiver for order, with a separate phase choice allowed for each class. For amplitudes a,b including every spectator coordinate put

    (X,Y,Z) = (2 Re ⟨a,b⟩, 2 Im ⟨a,b⟩, ‖a‖²−‖b‖²).

Now a puts the numerically lesser charge first. These are unnormalized vectors, averaged linearly for mixtures. For a direction n the accepted probability contributes half the class weight plus n·(X,Y,Z)/2. Maximizing independently in each class shows that the sum of vector changes in Euclidean norm is at most 2δ per link. This follows from three quadratures per class with a supplied phase standard. It concerns the probabilities from the same input ensemble on fresh copies.

**Two local constraints.** On a given link let d be the signed difference of the two possible squared cuts divided by 216. Every link has a layer touching neither endpoint. Across this parked layer X+iY rotates by 2d. The other contacts act identically on both alternatives because their total charge and every other cut agree. Thus at the parked stop

    Σ 2|sin d| √(X²+Y²) ≤ 2δ.

Here and below the sums are over classes on that link. Every nonzero |d| lies in [1/216,1/6]. Moving to count zero therefore gives Σ_{d≠0} |X| < 220δ for δ positive. At the active input Σ |dX| ≤ [(1/6)/sin(1/6) + 1/3]δ.

At the active visit the vector rotates about (−g,0,d) through 2w, with g = π/4 and w = √(g²+d²). Its displacement has length at least 2 sin(w) |gZ + dX|/w. This follows by taking the component perpendicular to the axis in the X,Z plane. Since sin w ≥ 1/√2, the active comparison and one transfer back to count zero give

    Σ |Z| ≤ [2 + ((1/6)/sin(1/6) + 1/3)/g + √2 √(g²+1/36)/g]δ ≤ 5.2δ.

Both conclusions hold with zero right sides when δ vanishes. No interval of fractional visits is assumed.

**An integer bound from charge records.** On a sharp charge layout let Q be the sum of the squared cuts. Let N count edges with d ≠ 0 and z be +1 or −1 for the orientation of each applicable unequal class, zero otherwise. With the fixed coefficients b in the [calculation](stationary_tag.py), indexed by link, lesser charge, greater charge and preceding cut in lexical order, all 13,860 charge layouts satisfy

    Q/27 + (157/200) N − Σ (b/128) z ≥ 518692/86400 > 6.

A linear program suggested these coefficients. The proof checks every integer inequality directly, with |b| ≤ 409. The charge comparisons commute and their average z values are the corresponding Z at count zero. Equal-charge and resonant exchanges have nonnegative cost. On the remaining classes the exchange term is g times their weight minus gX. Consequently

    H > 6 − 11 (3.2 × 5.2 + .786 × 220) δ,
    D ≥ H − (44/3 + 22g) δ > 6 − 2120δ.

The second line transfers each of 44 electric and 11 exchange comparisons to its actual stop. It uses only the stated binary changes. The first line does not presume that a stationary report means an unseen stationary microscopic configuration.

This test excludes a low-cost release with unchanged local readings at **every** count. A repeating set of four different readings remains possible. No result here identifies the original two baryons, supplies a conserved binding energy or excludes a low stationary line of the full sweep. The precision needed to certify an upper bound on δ from many separately estimated classes would require their combined error budget.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_13
.venv/bin/python -B -W error -m "$p.stationary_tag"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_stationary_tag"
~~~
