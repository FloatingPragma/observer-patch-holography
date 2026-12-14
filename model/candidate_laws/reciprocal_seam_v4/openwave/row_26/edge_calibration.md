# Which boundary records predict the entropy inside?

**Two observers predict the response of the entire 27-outcome triple from three ordinary colour repeats.** A change invisible to every separate adjacent pair at release changes the predicted slope by .15716358 nats. The same entropy calibration works on all three overlapping triples at a supplied strength. At the strength suggested by one physical interpretation of the contact action, **no preparation gives the required overlapping records**, even with unrestricted coherences.

[Replay](edge_calibration.py) · [Rates](edge_calibration.json) · [Tests](test_edge_calibration.py) · [Coherence control](edge_coherence.md) · [Stress normalization](stress_scale.md)

## 2a · One history at the end of the guide

Use the [Level 4 release](shared_relays.md) 291–290–481–483–480, seed 2026120113, release `20261203-electric-seams-v1`, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Use the same exterior and all three colours. The visits are A on links 1,3 and B on 2,4. Count local continuing records, including waits. These are prepared follow-ups on the archived path. Read each requested comparison on fresh copies, leaving earlier visits undisturbed. No outcomes are dropped.

Take the triple 481–483–480 at an A origin. Compare colour repeats on the [four bases](live_source.md). Observer 480 reads across the preceding B, 481 across A and 480 across the next B. Call these rates r₋, r₀, r₊. To include the preceding contact, prepare its input by pulling the specified A-origin preparation back through B, then **run B forward**. This is a supplied launch. A fresh copy observed over only one visit supplies each rate.

Give the A-origin triple a complete readout resolving the symmetric, two mixed and alternating outcomes S,L,H,A with multiplicities 10,8,8,1. Here the last A denotes an outcome. Resolve every label within each branch. At the reference below each label in a branch has the same probability. The entropy slope H′ is for an infinitesimal unlabelled admixture of the trial into that reference. Write Δ for trial less reference in a rate. Then

    H′ = −4g Δ(2r₋ + 3r₀ + 2r₊).

Put one marker of colour 2 among four of colour 1. Prepare (|481⟩ ± i |480⟩)/√2. No adjacent pair contains both alternatives. Tracing over either marked address removes the interference, so every separate adjacent pair table at A agrees, even with a different analyser. Marking which address holds the marker and forgetting the mark gives the last row.

| Trial | Previous repeat | Current repeat | Next repeat | H′ from the independent triple table |
|---|---:|---:|---:|---:|
| Reference | .69076346 | .69076346 | .69076346 | 0 |
| Plus | .6875 | .6875 | .71875 | −.02492976 |
| Minus | .6875 | .6875 | .59375 | .13223382 |
| Marked | .6875 | .6875 | .65625 | .05365203 |

At absolute repeat error ε the two-arm prediction costs at most 56gε, below .00089 nats for ε=.0001. The independent entropy measurement needs its own error budget. The three rates use two endpoints of the selected triple. The [whole path comparison](boundary_history.md) has different endpoints, interventions and scope.

## Where 2, 3, 2 come from

Let a be the upcoming active link of a triple, b the other link, p the odd projector and T = I−(1+i)p. Start with the [local interior score](source_transport.md) q = pₐ + 2Tₐ†p_b Tₐ. Allow real linear corrections on the two adjacent instantaneous odds,

    h(a,b) = q + c pₐ + d p_b.

Require that every normalized variation of a faithful local reference gives entropy derivative g δ⟨h⟩ in an eigenbasis of h, at the same g>0 at successive counts. Moving weight between any two outcomes then forces each diagonal probability to be proportional to exp(−g h). Require in addition that dephasing in this basis leaves the first reference unchanged. This extra hypothesis matters. The [indistinguishable slopes control](edge_coherence.md) shows how to test it and why slopes alone do not force these coefficients.

On the end triple, A acts by Tₐ alone. The other A contact is outside. At the next origin a,b exchange roles and h has the same spectrum by reflection. The prescribed diagonal has exactly the original purity. Unitary propagation preserves that purity, so the sum of squared off-diagonal elements must be zero. Taking the unique Hermitian logarithm gives Tₐ h(a,b) Tₐ† = h(b,a). Use the [swap identity](source_transport.md) pₐ+2Tₐ p_b Tₐ† = p_b+2T_b†pₐ T_b. The difference is

    (c−d)pₐ + (2−c)p_b + (d−2)Tₐ p_b Tₐ† = 0.

Only the last operator has a nonzero imaginary part. The other two are independent. Hence **c=d=2**, and h equals seven times the [local branch reading](full_branches.md). Its means on the end triple are 3pₐ + 2p_b + 2p_b′. The b odds before and after the previous B agree because B commutes with that sign. Across A the rightmost holder waits. Thus p_b′ is the actual next b rate. Substitution of p=3−4r proves the endpoint prediction for arbitrary inputs, including moving variations. The [middle triple](middle_edge.md) has a different boundary comparison. These coefficients concern the entropy reader. They leave the conserved energy and repair law unchanged.

## A common preparation with all 27 labels

The four h eigenvalues are 0, (7−√7)/2, (7+√7)/2, 7. Denote their respective exponential weights exp(−g h) by S,L,H,A in this paragraph. Set Z=10S+8L+8H+A. Supply g=2s/7≈.15716358 from the earlier [restricted calibration](patch_charge.md). On the five holders let F be the B-after-A sweep, P the fully symmetric projector and Re the Hermitian part. Prepare

    r = 2(L−H)/√7,     α = A+r,     β = r+i(2(L+H)−4α)/3,
    ρ = [α I/9 + Re(β F/(2−i)²) + (10/21)(S−α−r) P] / Z.

Each end traced out multiplies the remaining sweep by 2−i, the partial trace of one three-colour turn. Eliminating two ends leaves the isolated two-contact sweep f in the local order. The symmetric projector reduces to 21/10 times the triple symmetric projector by common rotation invariance and the traces. The eigenvalues of f on the four branches are 1, (√7−3i)/4, (−√7−3i)/4, −1. Substitution gives precisely the desired triple probabilities per label and trace one. The [rational bounds](test_edge_calibration.py) give S−α−r>.29 and α/9−|β|/5>.014, so this is a positive preparation. Through A the formula replaces BA by AB. B restores the original. The same reductions hold on every undisturbed visit.

The reference chooses the gain explicitly. Its own two-holder log ratio is .47634857, different from the supplied s=.55007253. The [full-support pair calculation](patch_charge.md#a-precise-consistency-test) leaves only zero for that self-calibration. The identity here concerns all local variations at the specified reference. No absolute gravitational coupling follows from choosing it.

## Recover the conserved source on unrestricted colours

This reference includes the alternating outcome. It also gives a [check on the conserved total](test_edge_sum.py) using entropy changes measured on separate copies. Write s* = .4763485675… for its own pair log ratio. Each adjacent pair is uniform within signs by common colour symmetry. Hence each pair entropy derivative is s* times its odd derivative even for a variation breaking that symmetry. Sum the three full triple slopes. The two exterior contacts contribute the endpoint scores of Q exactly. Each overlap link occurs twice with coefficient two. Thus

    Σ δH_triple − (4g/s*) Σ δH_overlap = g δQ,     4g/s* ≈ 1.31973594.

The overlap sum uses links 2 and 3. For the marked trial, subtracting overlaps once instead gives −.08722565, then −.10626387 on the next count. The corrected answer is −.09120200 at both. This fixes the only conserved coefficient within this one-parameter family. The [previous restriction](source_transport.md#which-entropy-has-this-source) gave 8/7 at a different pair reference. The linear combination of slopes provides a measured check on Q. It would take an additional proof to identify it with the entropy of one physical region.

## A comparison that no strong reference passes

Here L,H,A denote **total probabilities** on a triple. Set k=3√7/8, L* = (L+H+k(L−H))/2 and H* = L+H−L*. At each stop take all three consecutive triples on separate copies, reversing the local visit order at odd stops. Use

    W = 2L*₂ − (3/2)(L*₁+L*₃) + 12H*₂ + 8(A₁+A₂+A₃).

**On every input** the average W is nonnegative over counts 0,1,4 with weights 3,2,5. It is also nonnegative over 0 through 6 with equal weights. No stationarity is needed. These are two particular tests, with no claim of minimum duration.

For a common Gibbs reading the ratio of this mean to the low branch probability is

    (11−13k)/2 + (11+13k) exp(−√7 g)/2 + 3 exp(−(7+√7)g/2).

It decreases with g and is below −.077 at g=1 by rational bounds. Hence **no finite g≥1 works**, even if all unmeasured coherences are free. At π²/8 the mean would be −.02499505. Errors of .0001 on each L,H,A change the mean by at most .0041, since the two starred readings are convex combinations. There is no uniform absolute separation as g grows without bound. Passing this test alone cannot certify a reference. It leaves the intervening range of gains undecided.

### Integer verification

On the thirty words containing two of one colour, two of another and one of the third, form the outcome operators. With M=L+H, the relation √7(L−H)=7M−2h+14A removes irrational entries. Six times A is the alternating sum of the six permutation matrices. Let U be A-layer propagation followed by reflection. This returns the instrument to the same orientation. The mean numerator for stop weights w is Σ wⱼ (U†)ʲ W Uʲ. The [code](edge_calibration.py) multiplies by 192 × 16ⁿ for last count n, using the integer numerator 4U. Each row or column of 4U has at most four nonzero entries and Euclidean norm four. With the initial bound 2¹⁶, at most seven summands and six conjugations the intermediate integer components stay below 2⁵³ by unitarity (the operator norm of 192W is at most 192 × 41). The row sums vanish. Delete the last row and column, since a constant can be subtracted from all amplitudes without changing the quadratic form. The resulting Hermitian form on 29 complex coordinates has **58 positive leading minors** on real and imaginary parts in each test, certified by fraction-free integer elimination.

Every operator here is a sum of permutations of holders. It preserves each inventory. Let D sum the operations changing one colour j to i, commuting with all holder permutations. On the target inventory DD†=D†D+(nᵢ−nⱼ)I by expanding the two sums. When nᵢ>nⱼ this makes D onto. A negative eigenvalue in the target would pull back by D† to a nonzero eigenvector of the same eigenvalue in the previous inventory. From 221 one reaches 311 and 320, then 410 and 500, up to relabelling. This covers all 243 words and their coherent combinations.

## 2b · What is left to establish

The [flat-ball proposal](stress_scale.md) at radius one spacing, with light speed one spacing per count and the action identified with the longitudinal trace, assigns π²/8 to q at the centre. Even granting extra contact terms at its two edges while keeping this coefficient and the diagonal reference condition fails the test. A different physical source, additional transverse responses, an extended joint history or a different relation between proper length and count is outside that exclusion.

If the end triple were a proper region and the two variations preserved its volume, [fixed-volume stationarity](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L254-L293) would predict η[A′(minus)−A′(plus)] = −.15716358. An independent survey would have to distinguish the arms despite the equal instantaneous adjacent pairs. The repeated colours give a measurable boundary predictor. Calling this predictor an area would insert the premise. Proper volume, area, metric stress and their common calibration remain open.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$m.edge_calibration"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_edge_calibration" "$m.test_edge_coherence" "$m.test_middle_edge" "$m.test_edge_sum"
~~~
