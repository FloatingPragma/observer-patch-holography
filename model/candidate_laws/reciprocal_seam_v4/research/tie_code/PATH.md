# A moving charge profile on a 456-seat Level 202 path

**After one layer the fifth occupied rank moves right by 0.108523 links in the mean.** Reversing the phases of the launch leaves its initial charge and position probabilities unchanged but gives only 0.00000283 links. The neutral preparation has a positive centre and negative outer charge. Both charge classes have the same positional dynamics and sign comparison.

[Transfer and readers](path.py) · [Checks](test_path.py) · [Label preparation and payment](README.md) · [Finite launch](../strings/FINITE.md) · [Separation inequality](../tie_price/BOUND.md)

## Which observers compare

Use release `20261203-electric-seams-v1`, Level 202 radius 7904, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. The path has 456 distinct active seats from **1557807087** to **1557806850**. Observer **1557806862** at the next link holds the companion. The path ends in the same ten seats as the [single-vacancy test](README.md). The archive supplies contacts. All launches, timing, payment and detector operations here are simulated on fresh copies.

Join the deposited [aperture](../../../reciprocal_seam/openwave/row_04/phase-aperture.json) and [halo](../../../reciprocal_seam/openwave/row_04/persistence-halo.json) at mutually enrolled pairs. Exclude the last nine seats and companion. Take the deepest branch of a depth-first tree from the first of the ten seats, visiting neighbours in increasing order. Reverse it and append the excluded seats and companion. The [replay](path.py) checks both input hashes, the entire ordered route and, with the drive, every native address, reciprocal slot, core flag, priority, pair of receipts and oriented electric change. These priorities do not supply the alternating order used here.

Number seats 0 through 455. Park all other contacts, the face step and the companion. Start with even left endpoints and alternate disjoint layers. Compare terminal reports on separate copies after each agreed list. A layer is a list of operations. No conversion to elapsed time is assumed.

* On every occupied placement use the same ordered nine-label camera preparation. The right-hand leg carries 0 for N or 3 thirds for P to the compensating stock. The left reading is zero. The prefix proof gives minimum common totals of 7,238 and 16,221 units of 1/18, respectively, over the 455 active links **if every placement is admitted**.
* For one experiment covering both classes, controls and booked returns, use **36 per active link**, including its electric reading squared, plus the separate fixed leg price. Any prefix of any permutation of the six colours and three weak labels lies between −6 and 6. Each reserve remains coherent. These are supplied funds. No energy source is inferred.
* Check occupancy, charge, exchange signs and translation on separate copies. At fixed final positions, the detectors may restore the vacancy pattern by paid full exchanges before the [ordered camera comparison](README.md). For the two-site translation comparison bring the two empty seats on the right to the left in two successive sweeps. Compare that translated copy with idle, retaining all links and registers. No label crosses another in this operation.

## What is actually read

Use the [96-seat packet](../strings/FINITE.md) on seats 180 through 275, observers 1557803291 through 1557806428. For each rank compare its mean seat on fresh preparations at launch and after the first layer. For a given even pair let A and B be its amplitudes on 10 and 01 at the specified rank. Its contribution to the mean displacement is |iA+B|²/2 − |B|². The other disjoint gates cancel. The replay sums over the exterior prefix and suffix with integer arithmetic. All nine means move right by between 0.10 and 0.12 links. The opening comparison above uses the fifth.

Choose the fifth occupied seat as centre before reading charges. Around it compare the two boundary fluxes of the interval extending one path link either way. Their outward sum divided by three gives the enclosed charge in e. At launch the mean is **+0.22148204 e for N and zero for P**. For N it is (1 + the probabilities of the fourth and sixth ranks being immediately adjacent)/9. The script contracts both events using the launch amplitudes. Randomizing label order uniformly at fixed inventory and fixed position distribution gives zero for N. The centre alone gives +1/9 e for N and zero for P, compared with zero and +1/9 e under randomization.

The following prediction applies at every occupancy report, before reading charge. Rank means are independent of position because every funded vacancy move acts identically on the ordered labels. In N the interval above has mean between +1/9 and +1/3 e and the exterior has the opposite mean. On either side put d₁ < d₂ < d₃ < d₄ for the four positive distances from the centre. Each side contributes

    N     (2d₁² − d₂² − d₃² − d₄²)/18 ≤ −27/18
    P            (d₂² + d₃² + d₄²)/6  ≥ 29/6

to the signed second moment in e times links squared. Substitute dⱼ ≥ d₁+j−1 and d₁ ≥ 1. Thus the entire N moment is at most −3 and P at least 29/3, even with gaps. Distances are on the chosen path with other comparisons parked. No equivalence to a physical radius or to the original camera shells has been proved.

## What the finite readings exclude

Consider the infinite-path description of the compact launch, extended by vacant positions. Each layer can move a tag by at most one site. Leave two spare seats at both ends for the sign and translation measurements. Through the indicated number of layers, complete-period readings on the supplied path agree exactly with those on the infinite path. The observations here do not require infinite funding. This agreement does not extend through later boundary reflections.

| Launch support | Layers | Mean Q at most | Mean split floor at least | Weight strictly below floor at least |
|---|---:|---:|---:|---:|
| 96 seats | 178 | .446394 | .446959 | 2.31% |
| 279 seats | 86 | .448114 | .461162 | 53.42% |

Q denotes the [dimensionless local sign comparison](../tie_price/README.md). The last column bounds a spectral fraction in the infinite-path description. It does not count surviving particles. Use K for the two-site translation angle, y = 1−|cos(K/2)| and

    L(y) = 4y/9,      F(y) = 8y/(9+√(81−16y)).

At each K all nine-tag readings obey Q ≥ L(y). Two or more asymptotically independent fragments obey Q ≥ F(y). The function F is increasing and convex by rationalization. Hence the mean floor is at least F(1−√((1+Re⟨R²⟩)/2)), using the measured overlap with a two-site translation R². Since F−L increases from zero to 8/(9+√65)−4/9, the probability of Q < F in the joint spectrum of Q and cell translation is at least

    (lower bound on mean F − upper bound on mean Q) / (8/(9+√65)−4/9).

This follows by bounding F−Q by zero outside that event and by the denominator on it. The 96-seat row uses the separate [integer contraction](../strings/finite.py).

### A second, conservative construction

On seats 88 through 366, observers 1557807060 through 1557804900, take the [nine-tag mode](../strings/README.md) at t = (1+√82)/2. Keep only spans at most 80 and renormalize. In the first tag's 100 possible cells multiply the common relative vector by (−1)ʲ √(2/101) sin(πj/101) for j = 1,…,100. Both parities fit since 2·100+80−1 = 279. This is a supplied correlated preparation.

1. The discarded relative probability ε is less than 0.000020065. For an exact check let uₛ be the weight of span s ending on even parity after each tag. The odd weight is its algebraic conjugate under √82 ↦ −√82. Start at u₁ = (1+1/√82)/2. For gap j set d = j(9−j), C = 2d(1+1/√82)/81 and T = 4d²/(81·82). The geometric gap probabilities of the mode give vₛ = C conjugate(uₛ₋₁) + (C−T)uₛ₋₂ + (1−4d/81+T)vₛ₋₂. The first two terms add a distance of one or two. The last adds further pairs of vacancies. The replay uses rational coefficient pairs.
2. On the nine-tag sector Q has norm at most 81. Each triple density is bounded by six, vanishes on three vacancies, and at most 27 triples touch a given configuration. The mean divides the sum by two. Since the uncut relative vector has price 4/9, its normalized truncation costs at most 4/9 + (81−4/9)ε/(1−ε). Expand Q−4/9 on the discarded vector to see this.
3. Q shifts the first tag's cell by at most one. The sine envelope multiplies the intercell terms at K = π by cos(π/101). Only three triples containing the first occupied site can change its cell. Each has off-diagonal absolute row sum at most 2√2 before the factor 1/2. Hermiticity bounds the price increase by 3√2(1−cos(π/101)). The same envelope gives Re⟨R²⟩ = −cos(π/101). The replay uses π < 3.141593 and outward rational bounds on square roots.

**Scope.** Both launches exclude an entirely separated channel in this comparison. They retain the supplied rank profile and internal signs through motion. The sign sum is identical for different internal preparations on the same positions. It supplies neither an independently calibrated breakup energy nor a mass difference. A physically priced source, the spatial calibration, the choice of packet and the relation of these visits to autonomous observer records remain open.

Run from the research root. Omit `--mounted` for deposited sources only.

    m=model.candidate_laws.reciprocal_seam_v4.research.tie_code
    .venv/bin/python -B -W error -m "$m.path" --mounted
    .venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_path"
