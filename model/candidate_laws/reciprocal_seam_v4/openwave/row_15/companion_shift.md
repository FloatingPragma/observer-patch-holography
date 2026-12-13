# Can the moving companion reverse a conserved price comparison?

**Yes for a particular stationary calibration.** Coherently placing the companion at either of two seats changes the inferred N minus P price from −π/24 to +π/24 radians per four counts when the relative sign is reversed. Every sharp launch probability stays fixed. The original six compact launches and sixteen separated controls all agree on this calibration. More generally they agree on **every** conserved reading compatible with all the signed electric cuts and conserved through each of the four visits.

[Calculation](companion_shift.py) · [Predicted records](companion_shift.json) · [Exact checks](test_companion_shift.py) · [Sweep comparison](../row_13/sweep_cuts.md)

## What the holders compare

Use the [signed ten and sixteen minimum-price splits](../row_13/escape.md#one-launch-and-one-release), including the moving tenth member. Holders 1557806156 through 1557806862 count their continuing records from release, including waits. Four counts form a sweep. Keep the same exterior zero, parked faces, internal registrations, flux writes, signs and order. The preparation and apparatus here are supplied for simulated follow-ups. The recorded Level 202 path supplies the addresses and priorities.

On a stopped copy resolve the signed cuts. Their differences identify the six colour seats, the two lowers and four neutral seats. **Do not resolve upper versus vacancy** on the neutral seats. Choose two of the four uniformly and read the odd sign of interchanging their contents. A calibrated comparison can bring the two addressed seats together by booked whole exchanges, test the sign, and undo the routing. Include every write and calibrate any relative phase. Only the two endpoints are interchanged in the compared alternative. Stop fresh copies independently for each reading. No sign is copied in flight.

Let K be the mean of the six transpositions on these neutral ranks. Its expectation is 1 − 2 times the odd probability. Unrelated charge swaps preserve the neutral order. Neutral swaps conjugate the sum into itself. Thus K commutes with every cut and every active generator, including during a visit. In the six orders of two uppers and two vacancies,

    6K = I + J − T,

where J has all entries one and T interchanges every upper and vacancy. Each order is fixed twice, connects once to each order differing by one transposition and never connects to its complement. The constant ray has K = 1, the three T-odd rays have K = 1/3, and the remaining two have K = 0. The three weights reported in the receipt are computed from these projections. The single random pair test needs only their weighted mean.

## Which conserved readings does this exhaust?

Work on the whole 415,800-dimensional sector of this release, including all five signed colour directions. Require the same observable X to commute with the signed cuts and with each **unit-duration** visit Aⱼ. Cut compatibility means that resolving those electric readings leaves X compatible as an operator on every input. This is stronger than being able to read X on a different copy.

1. The cut records separate 13,860 charge layouts q. Each block X_q acts on the same six neutral orders and five colour directions, ranked from left to right.
2. At a fixed layout the block of a visit leaving the layout unchanged is a nonzero scalar times the product R of equal-charge rotations on its active pairs. A block swapping just one unequal pair is another nonzero scalar times the **same** R in the ordered bases. Disjoint contacts do not change ranks on the other pairs. For an unequal pair the two-word frequency is √(g² + δ²) with g = π/4, δ the squared cut difference divided by 216, and |δ| ≤ 1/6. Both the sine and cosine are positive, so neither the hop nor the stay vanishes. The diagonal block gives X_q R = R X_q. The hop gives X_q′ R = R X_q. As R is unitary these words have equal blocks. Adjacent unequal exchanges connect every layout because every bond occurs.
3. The fourth visit has just bond 5,6. Every adjacent colour rank and every adjacent neutral rank can occupy that bond. At equal charge the rotation has distinct eigenvalues 1 and −i, so the common block commutes with each of these transpositions separately.
4. On six colours the commutant is scalar. The [integer orbit check](test_companion_shift.py) starts from the 48 signed terms in 90 orderings, closes under adjacent moves in five dimensions and solves the matrix commutation equations over the rationals. The rank is 24 of 25. Each adjacent transposition has trace −1. On the neutral orders the permutation group has three orbits on ordered pairs of two-subsets, classified by intersection size. A commuting matrix is constant on each orbit. The three independent matrices I, K, K² exhaust these possibilities.

Consequently X is a polynomial in K of degree at most two. This proof uses the four separate visits. A price conserved only over a complete sweep has a different hypothesis.

Each sharp neutral order has weights (1/3, 1/2, 1/6) on K = (0, 1/3, 1). All 162 signed terms before resolving colours and all sixteen prepared determinant splits have **178 distinct charge layouts** together. The check enumerates them. Hence every normalized superposition of all 22 inputs has those same weights. Even the probability distribution of X alone agrees. Joint records including the layout can distinguish the preparations. A price sensitive to coherences between different charge layouts need not agree.

## How much of the duration price does this measure?

For a matched calibration on separate copies resolve only the electric layout and forget the answer, then uniformly permute all twelve seats using ideal whole exchanges including their writes. Keep the phase convention fixed. The first step destroys coherence between different layouts. The second randomizes the layout and averages independently over the internal colour and neutral permutations. The preceding commutant proof implies that within each K sector this gives the normalized identity with its original probability. This preparation is stationary even within each visit. This randomization is a supplied calibration, with its own costs excluded. It is not an account of how a free release equilibrates.

On these copies the [duration derivative](../consensus/lapse.md#the-finite-action-and-a-conserved-part-of-its-derivative) summed over four counts equals the sum of the four stationary means. At prefix j the expected squared cut is 2j(12−j)/11 by sampling without replacement. This sums to 52 per count. Only equal-charge pairs contribute to the exchange trace. Over eleven bonds the expected counts of colour pairs, lower pairs and neutral pairs are 5/2, 1/6 and 1. Their respective mean signs are −1/5, 1 and ⟨K⟩. Therefore

    stationary radians per sweep = 52/27 + (π/4)(34/3 − ⟨K⟩).

Equivalently this is the trace-orthogonal projection of the four-count duration observable onto the proved conserved algebra, since the calibration takes the normalized trace in each sector. The same projection follows after any number of free sweeps or their time average. The rest of the unrandomized time average is undetermined.

## Change only the companion preparation

Prepare the normalized sum or difference of each original launch with its version interchanging seats 10,11, including the field change. The first nine stay as prepared. N has an upper companion. Its two arms differ by one neutral transposition, with off-diagonal element 1/6 in K. P has a lower companion. Its two arms have distinct charge records, with zero off-diagonal element. Different signed terms cannot interfere in this comparison because their first nine charge layouts remain distinct within each class. This holds for any coherent minority amplitudes within a class.

| Preparation | Random neutral odd probability | Stationary radians per sweep |
|---|---:|---:|
| Original launches or separated controls | 1/3 | 10.565306 |
| N sum | 1/4 | 10.434406 |
| N difference | 5/12 | 10.696205 |
| P sum or difference | 1/3 | 10.565306 |

The simulation checks every visit of one sweep on minority A and a separately prepared split. Marking which seat the companion occupied destroys the interference and restores 1/3 in both classes. If each measured odd probability has absolute error below 1/24 the two opposite signs of the comparison survive, assuming the calibrated positive exchange price. These are predicted probabilities, without a finite sampling claim.

**Check without the randomization.** On fresh copies stopped just before each of the four visits, sum the four [electric and exchange prices](../row_13/work.md). For minority A the original N minus P is +.053045 radians in the first sweep. The companion sum gives −.106371 and the difference −.105204. The two P preparations alone differ by more than .78 radian even though their K readings agree. Thus the stationary comparison cannot be substituted for the first sweep of the localized launch.

The reading distinguishes a change due to the mobile companion at fixed sharp launch probabilities. This calibration removes the spatial correlations of the original releases. It cannot determine their full conserved mean duration difference, a breakup threshold, a binding energy or either nine's rest mass.

## Replay

Release `20261203-electric-seams-v1`, radius 7,904. Manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. Omit `--mounted` to use the deposited inputs.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_15
.venv/bin/python -B -W error -m "$p.companion_shift" --mounted
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_companion_shift"
~~~
