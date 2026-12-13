# Can a released packet become two neutral colour determinants?

**Complete separation into the tested class is excluded at every completed count on one finite guide.** The two fragments can touch, the dividing cut can vary coherently and either side may carry the available neutral labels. For every private input after the fourth filter the weight outside that entire class exceeds **0.0000011**. This is a small guaranteed remainder. The test permits a very large split probability.

[Calculation](whole_release.py) · [Frequencies](whole_release.json) · [Independent propagation checks](test_whole_release.py) · [The four filters](filtered_split.md) · [Cost counterexample](../row_15/clock_alias.md)

## One reading that survives free motion

Use the [distributed release](protected_split.md) on the twelve holders 1557806156 through 1557806862. Level 202, radius 7,904, release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac` supplies the route and priorities. These are simulations of additional releases with parked faces, zero exterior and all writes retained. The clock counts continuing records on the aligned holders, including waits. No intervening measurement occurs.

At stop t test P, the coherent uniform combination of the six orders of two uppers and two vacancies for each charged layout. Score a fair coin on failure. On success compare the next four visits Uₜ with a balanced bypass, erasing arm marks and using a calibrated common phase 1.82. For the recorded plus probability p,

    Rₜ = P Re[exp(1.82 i) Uₜ] P,       2p − 1 = mean Rₜ.

The real part of an operator is its Hermitian part. P commutes with each visit. Electric comparisons see the same zero charges, exchanges of two neutral neighbours fix the uniform combination and crossings with a charged neighbour carry it to the next layout. Let Gₜ be the next visit. Periodicity gives Uₜ₊₁ Gₜ = Gₜ Uₜ. Thus Gₜ† Rₜ₊₁ Gₜ = Rₜ exactly. The conclusion for arbitrarily late stops depends on intact periodic motion. It needs no extrapolation of a fitted decay rate.

The [36 probes](escape.md#how-36-binary-frequencies-suffice) recover the quadratic form on each six-dimensional launch. The integer test allows 10⁻⁶ absolute error per plus probability, including the phase calibration, with 16 times that allowance on the reconstructed probability operator. The resulting lower bounds hold on every superposition and mixture.

| Released family | Lower bound on 2p − 1 | What the comparison excludes |
|---|---:|---|
| A, initial low preparation | .9430 | A recorded choice of dividing cut at origins 0 and 3 |
| B, three further passes | .9604 | Even coherent cuts at origins 0 and 3 |
| C, four further passes | .9614 | Even coherent cuts at all four origins |

The [shifted control](filtered_split.md#why-add-one-more-pass) matches **every bypass phase** on some B input. Adding one pass is sufficient for the stronger statement. With the stated input corrections the full C preparation succeeds with probability .6270432 from the supplied low modes. Its overlap with the original sharp launches is minute.

## What counts as separation?

A cut after d holders, d = 4,…,8, must leave three positives and one lower on each side. Within each fragment the three ordered positive ranks carry the alternating colour tensor. Include every other placement, every neutral order and any entanglement compatible with those two tensors. Let S be the linear span of all such outputs. A classical choice of cut is a weaker rival. The [separate gap argument](conserved_tag.md) allows more colour alternatives but needs fixed empty or neutral seats.

P preserves S. Outside P the score is zero. Inside P each legal word has exactly one allowed product of the two colour tensors. The five cuts give 1120, 2800, 3600, 2800 and 1120 columns with overlaps, or **7920 distinct orthonormal columns** altogether. Embed these columns in the 69,300-dimensional propagation space. Evolve with the full interaction, including the bridge. Compress only at the two ends of the comparison. Intermediate alternatives can leave S and return.

| Starting count modulo four | Upper bound for one specified cut | Upper bound on the whole span |
|---|---:|---:|
| 0 or 3 | .9151 | .9591 |
| 1 or 2 | use the span bound | .9608 |

A coherent rival actually attains over .958 at origin 0. Using the single-cut ceiling for coherent cuts would substantially overstate the result.

## How the upper bounds were checked

Each contact generator is real symmetric in the comparison basis. Transposition reverses the sweep. Reflecting the twelve seats exchanges layers (8,4,0) and (6,10,2), preserves (9,3,7,1) and (5) as sets, and preserves squared cuts because total charge is zero. Reversing the ordered colour triples gives the same determinant product up to a common sign. Thus reflection of the transpose sends origin j to 3−j with the same compressed Hermitian spectrum. The test checks the maps on sampled columns and directly compares the native visits with the sparse calculation.

For H the compressed score, check positivity of λI − H at λ = .9590 and .9607 respectively. Partition columns by whether the first six seats have fewer than, exactly, or more than four charged holders. Only link 5 can change this number, by at most one, so the two extreme blocks have zero direct coupling. Factor each 2160-column side block as LL†, solve LX equal to its coupling to the centre, and factor the 3600-column centre after subtracting both X†X. For the five single cuts use a direct factor at .9150. Maximum absolute row sums of factor and link residuals, including adjoint links, are below 10⁻⁸ per block. This reconstructs a positive matrix within 3 × 10⁻⁸ in operator norm of each tested matrix. The table allows .0001 total operator error including construction, calibration and these residuals. The bounds are conditional on that numerical tolerance.

## From two frequencies to a weight

Let a be the free lower score and b the split upper score. Compare a purification with its normalized projection into S. Their overlap is the square root of the weight in S. A binary port measurement can only increase that overlap when replaced by the sum of the square roots of paired outcome probabilities, by Cauchy–Schwarz on each outcome. The latter is at most cos((acos b − acos a)/2) for a > b. Hence

    weight outside S ≥ sin²((acos b − acos a)/2).

This gives over .000005 on B at origins 0 and 3 and over .0000011 on C at **every** origin. With only one specified cut the corresponding guarantees for A and B at origins 0 and 3 exceed .0014 and .0043. A calibrated receiver retaining all alternatives outside S can use the [known-stop inverse](split_reach.md) on C, since this same bound applies to the smallest squared singular value. That recovery needs a separate coherent apparatus.

This excludes complete support on S at a chosen stop. It does not follow a trajectory through intervening measurements. Spatial compactness, a conserved binding energy, formation of this distributed preparation and the identity of the three weak members remain open. In particular [a second packet](../row_15/clock_alias.md) can pass the conserved comparison with a much higher visit cost.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_13
.venv/bin/python -B -W error -m "$p.whole_release"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_whole_release"
~~~
