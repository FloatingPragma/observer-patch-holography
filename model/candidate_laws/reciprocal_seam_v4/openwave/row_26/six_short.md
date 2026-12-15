# How early can pairs predict the steady scores?

**Compare letters on fresh copies at counts three and five.** Those two stops predict both changes in the [steady readings](steady_source.md), wall pressure o and central score Q. Even every pair through count four leaves both ambiguous. With the full six-letter histogram at launch as well, count three suffices.

[Exact decoder](six_short.py) · [Rank and precision checks](test_six_short.py) · [Preparation and controls](six_way.md)

## 2a · The records

Use the same Level 4 guide 288–291–290–481–483–480 indexed 0…5, release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Use the fifteen supplied matching contrasts with total absolute coefficient at most 1/2048. Start before A (12,34), alternate with B (01,23,45), and count continuing local records including waits. Stop after ABA or ABABA, without earlier measurements. At each stop compare two letters in one common basis. Keep every trial. Different pairs can use fresh copies.

Subtract the reference same-letter rate separately for each pair and stop. Stack the fifteen pairs in lexicographic order at three, then at five. Multiply that column by `decoder()` for changes in o and Q. The [steady end and wall detectors](steady_source.md) on separate copies give the held comparison. The forecast is an exact probability calculation, with all time weights confined to the definition of the target.

For each matching the launch change is invariant under collective colour rotation. All turns preserve this property. Hence a fixed-basis match has the same change as its rotation average (I + Swap)/4. The average is supported on the symmetric pair space and has trace three on dimension six. Propagate the swap backwards through each turn, then take its trace against each launch change. This gives the match matrix M for the two stops. For each target, average selected pair rows with their reflections, e.g. 03 with 25.

| Target | Count 3 | Count 5 |
|---|---|---|
| o | 03 04 14 23 | 02 04 05 13 14 23 |
| Q | 03 04 14 23 | 03 05 12 13 14 23 |

Each set of ten averaged rows is independent. Solve for their linear combination giving the [exact steady row](six_way.json) on all fifteen columns. This calibration uses the law, with no fit to the held observations.

## Why five is sharp for pair rates

Cumulative ranks through counts 0–5 are **0, 0, 1, 6, 11, 14**. Appending o and Q adds two through count four. For example, give each matching containing 01 or 02 coefficient 1/12288 and all others zero. No pair rate changes through four, but o decreases and Q increases. At five alone the rank is twelve and appending the two targets gives fourteen. Thus two stops are necessary within this horizon. At three and five together the sole hidden direction has all coefficients equal. Its operator commutes with every swap by permutation symmetry and has zero pair marginals. Waiting longer cannot reveal it in pair rates.

The rank argument covers arbitrary processing of the exact single-pair rates. A small multiple of every null direction is an admissible preparation. It excludes neither higher joint moments nor interventions.

## Three counts with a joint launch record

Use the [full launch histogram in one basis](six_readings.md) on separate copies. For each matching form the mean product of 3[same letter]−1 across its three pairs. These fifteen readings capture every possible histogram change on this family and have rank ten. Pair rates through count two lift the rank to eleven with both targets still ambiguous. At count three the pair rates together with the launch products have rank fifteen. Thus **three is the shortest duration** with this extra launch record and only pair rates thereafter. If the change is already known to be invisible in the common launch basis, count three alone recovers it.

Stack the reference-subtracted launch products and count-three rates as y. Stack `six_way.gram(2)` and `six_short.matches(3)` as H. Recover every coefficient by (HᵀH)⁻¹Hᵀy. This comparison requires only a single common colour basis across both stops.

## Required precision

For error ε in each reference-subtracted rate the two errors are bounded by **.424ε** and **7.489ε**. The absolute row sums are .42330546 and 7.48836911 to eight decimals. Each is optimal for linear prediction from these two stops under bounded rate errors. For each row d the tests exhibit x with max |Mx| = 1 and dMx equal to the absolute row sum. Every other exact decoder for that target has the same response on x.

For the three [controls](six_way.md) at t = 1/2048, errors at most .0000003 in each raw rate give disjoint predicted intervals for the two selective changes and the joint null in the (o,Q) plane. This is a resolution requirement. Neither sampling precision nor a response of physical area has been established here.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_six_short"
~~~
