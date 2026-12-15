# Which direction can the conserved action miss?

**The total duration response defines a positive frame in each tested field. The frames differ by .028176 in the comparison distance.** The ten individual readings across the two settings still miss one direction. Two preparations at distance ln 4 give exactly the same responses. The first holder can distinguish them with a vacancy test.

[Rates and matrices](action_frame.json) · [Calculation](action_frame.py) · [Tests](test_action_frame.py) · [Conserved duration](member_duration.md) · [Regional responses](member_regions.py) · [Independent reconstruction from charges](response_ranges.py)

## 2a · Compare the same launches

Use Level 202 group 4077605815, release `20261203-electric-seams-v1`, manifest SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. Use the same six homes and timing as the [duration test](member_duration.md). These are simulated follow-ups. The archive supplies the enrolled placement and ordering. We supply matched preparations, the field panel f=0 or −1, coherent alternatives and aligned readouts. Keep the exterior fixed within each panel. Count matched continuing records including waits.

The alternatives are a vacancy in place of one neutral upper, at 0,2,3 in that order. Their offsets are 1359201938, 1359201950 and 1359203431. For each launch measure the excess of the recurring duration response over intact on matched copies. For each contact count its electric term at both visits and its exchange term when active. Use radians per matched count. Each exposure reading is obtained from the electric and odd rates, averaged over the sweep and projected onto equal-phase blocks as in the duration calculation. No intermediate reading is made on any copy.

For a launch with density matrix ρ write

    Q = [ (1,−1,0)ᵀ/√2, (1,1,−2)ᵀ/√6 ],      K = Q†ρQ.

This is a convenient representation of the two alternatives perpendicular to the uniform placement. The uniform placement is equivalent to intact for the duration comparisons. The excess operators annihilate it. Let P denote the total excess operator restricted to Q. Each contact has its own Pₑ. The mean is tr(PK) even when tr K is below one. The [separate charge inversion](response_ranges.py) uses a different instrument to recover K.

## A frame supplied by positive readings

For positive definite two by two forms K,L take d(K,L) to be half the log ratio of the largest to the smallest generalized eigenvalue. The same distance occurs in the common-filter proposition of *Material carrier motion*, section `sec:collision-centre`. For two positive eigenvalues, the sum divided by twice the geometric mean is the hyperbolic cosine of half their log ratio. Consequently

    cosh d(K,L) = [det(K+L)−det K−det L] / [2√(det K det L)].
    tr(PK) = 2√(det P det K) cosh d(K,P⁻¹).

The second line follows by taking L=P⁻¹. Thus the normalized response has its unique minimum along the ray K proportional to P⁻¹. The identity uses the full transmitted weight in det K. A common invertible change K ↦ M K M† preserves the distance if P transforms by inverse congruence. Separate positive gains also leave the distance fixed, while changing the unnormalized reading. Rank-one pilots are boundary directions. The distance formula requires an interior input.

| Response | Eigenvalues at f=0 | Eigenvalues at f=−1 |
|---|---:|---:|
| Total | .074366, .590634 | .081338, .611349 |
| 02 | .110394, .202444 | .126248, .216449 |
| 45 | .091676, .198596 | .100128, .197722 |
| 01 | −.026656, .075943 | −.017441, .091916 |
| 24 | −.073635, .045517 | −.089900, .037058 |
| 35 | −.030152, .070872 | −.038723, .069230 |

Only the total and the two quiet links give positive frames. The strict-link signs are relative to intact. Their unsubtracted generators remain positive. The eigenvalues are calculated using the enrolled turns. The two total responses give extremal ratios 1.034450 and 1.094417 across the same pilots. Thus a change of scalar gain cannot remove their distance of .028175759. This comparison assumes common slot identification between panels. Arbitrary independent basis and filter changes would lose this conclusion.

### Independent sharp readings and error

For any of these conserved responses, write a,b,c for the three sharp placement excesses. The [first quiet turn and time reversal](member_duration.md#a-held-phase-test-with-no-phase-fit) apply separately to each contact. The electric and active exchange terms together commute with the layer serving that contact. On the waiting layer the electric term commutes with the other turns. The same time-reversal argument thus fixes the plus-phase reading to b. Using the [row-sum inverse](PriceReadout.lean), the upper triangle in Q is

    P₀₀ = a+b−c/2,    P₁₁ = 3c/2,    P₀₁ = √3 (a−b)(1+i)/2.

With absolute error ε on each sharp excess the two diagonal errors are at most 2.5ε and 1.5ε. The operator error is at most 6ε by the same inverse. Even at ε=.0001 the signs above survive. For the two total forms let (x,y) and (u,v) be their respective diagonal pairs, f=0 first. Comparing the two Q basis pilots bounds the distance below by

    ½ log[(x−2.5ε)(v−1.5ε)/((u+2.5ε)(y+1.5ε))] > .0255.

This is a required accuracy on each subtracted and calibrated reading. Numerical reproduction alone establishes no trial count.

## The lost direction and a local check

Write K₀₁=z. Every response reads a linear combination of K₀₀, K₁₁ and Re z + Im z. The five rows per panel span all three coordinates, with smallest singular values .005215 and .014012. The fourth component is absent even when both panels are combined.

Take the Hermitian matrix Y with zero diagonal and Y₀₁=(1−i)/√2. Prepare ρ±=Q K± Q† with K±=(I±.6Y)/2. This can be done by mixing the two Y eigenvectors with weights .8 and .2 in opposite orders. Keep the choice private. The twins give identical mean responses for every contact and the totals .332500027 and .346343765 in the two fields. They have distance ln 4 since their generalized eigenvalues are 4 and 1/4. Even their equal mixture has the same readings, though its distance to the first frame is 1.036100 instead of 1.307175.

On fresh copies ask only whether holder 0 reports a vacancy before A, or on another copy just after A. Keep every answer. On Q the first quiet visit is diag(−i,1) up to a common phase. Thus

    vacancy before = K₀₀/2 + K₁₁/6 + Re z /√3,
    vacancy after  = K₀₀/2 + K₁₁/6 + Im z /√3.

The twin readings are .455808 and .210859, exchanged after A. Errors below .122 per rate suffice to resolve their order. For launches supported in Q the difference supplies the missing fourth coordinate. With calibrated response rows, a vector of five price errors of Euclidean length δ costs at most δ divided by the smallest singular value in the three recovered coordinates. The extra difference costs at most 2√3 times the single vacancy error. Unrestricted coherence with the uniform slot can enter the vacancy reading and requires a separate control.

**2b · Scope.** This frame is a direction of minimum normalized response among measured preparations. The invariant calculation imports the distance convention. It does not transfer the collision apparatus or identify this distance with a spatial separation, relative velocity or clock lapse. Such a transfer would need agreement with independent timing or range records and the same stress assignment.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -W error -m "$m.action_frame"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_action_frame"
~~~
