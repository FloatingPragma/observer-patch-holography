# Can many quanta on rare trials explain the distant signal?

**The calibrated electric readings require a single-quantum contribution.** On fresh copies of the successful phase-corrected opening, a collector testing two specified modes would find exactly one quantum in those modes on more than **19.24%** of copies. All other modes may contain radiation. An extra filter would deliver a qubit correlated with the retained reference. Observers could check their agreement by comparing three pairs of signs.

This is a finite implication from simulated measurements, conditional on the optical law, mode calibration and [receiver error bounds](../PROOF.md#resolution-and-controls). The measured premises are the second moments at 52–56 and the reference signs on independent copies. The collector is an additional proposed instrument. The source uses all three contacts. It selects about 734 of every million prepared triples. The percentages below describe those selected copies.

| Question about the two collected modes | Bound from the distant readings | Prediction using the launch calculation |
|---|---:|---:|
| At least one quantum | >22.60% | 25.54% |
| Exactly one quantum | >19.24% | 25.51% |
| Exactly one and the filter succeeds | >16.58% | 21.95% |
| Squared Bell overlap given filter success | >0.9452 | 0.97687 |

The [launch calculation](PREDICTION.md) predicts about 161 filter successes per million starts. Marking the source position gives about 116, with Bell overlap only 0.48824. A separable signal gives at most 0.5 even with a local success flag chosen before the settings. At 150 records a fixed collector misses most of what the travelling collector sees. The comparison identifies a correlation carried by the radiation. It establishes no motion of the original material charge or count for the whole field. The packet measurement for [OW-04](../../quantum_flight/README.md) is a separate preparation.

[Reading and errors](../verdict.json) · [Calibration and bounds](bounds.json) · [Exact matrix check](MINORS.md) · [Filter and higher occupations](FILTER.md) · [Scalar proofs in Lean](Coverage.lean) · [Direct control](PREDICTION.md)

## Calibrating the receiver

Keep the 26 distinct free lines, oriented electric reading, trusted reference, matched copies and no entangled side channel from the [distant test](../README.md). The two-mode inference requires the receiver intensity on each line. We calculate it from the specified Level 1 chart. No displacement, number distribution or source rate enters the bounds. The comparison matrix D stays fixed at its published integers, including all phases.

Write C for the signed face boundaries, A for diagonal face areas in sixths, H = CᵀC and v for the transpose of row 82 of C, the seam 52–56. Write P and N for the monic characteristic polynomials of A⁻¹H and A⁻¹(H−vvᵀ), respectively. The determinant identity for a rank-one addition gives

    N(z)/P(z) − 1 = vᵀ(zA−H)⁻¹v.

At a simple positive root k of P the residue N(k)/P′(k) equals |vᵀA⁻¹ᐟ²u|² for the corresponding unit eigenvector u of A⁻¹ᐟ² H A⁻¹ᐟ². The null face direction has no electric response. The [free field convention](../../quantum_flight/launch.py) gives cᵢ² proportional to this residue divided by √(k(1−k/36)), normalized to sum to one. Increasing k orders the frequencies here. The signed mode convention must be shared with the detector. Changing a basis sign consistently changes no prediction.

The [exact calculation](certify.py) isolates all roots, evaluates the ratios by rational intervals and uses integer square roots to bound the line intensities to one part in 10¹² absolute. Allow up to 10⁻⁷ absolute error on each cᵢ² relative to the published lower endpoints. This is an additional calibration requirement. The contraction D makes the perturbation in D diag(c²) D† at most 10⁻⁷ in operator norm. Complex conjugation preserves its spectrum. The two sign changes of its characteristic polynomial inside the narrowed boxes prove the required eigenvalue bounds even with this error. [Tests](test_calibration.py) reproduce the intensities from the full numerical eigenbasis and reject reversed or missing lines.

## Exactly one in the two modes

Use α = 0.9072, τ = 0.572 and η = α(1+τ)−1 from the [filter derivation](FILTER.md). Its sector estimate gives

    W − ηL ≤ α(t₁ − (1+τ)s₁).

Only the sector with one quantum in the collected pair appears on the right. In the diagonal basis of the commutator matrix with eigenvalues a and b, the two inputs that can share an output give the block

    α [ −τa    √(ab) ]
      [ √(ab)  −τb   ].

The two remaining input directions have a nonpositive contribution. Subtract this block from 0.02866 times the identity. Both diagonal entries are positive. The determinant (0.02866+ατa)(0.02866+ατb)−α²ab is positive at all four corners checked in [certify.py](certify.py), hence throughout the rectangle by separate affinity. Consequently

    Pr(exactly one in the pair) ≥ (W−ηL)/0.02866 > 0.1924.

This uses W > 0.013654 and L ≤ 0.019096. The [Lean file](Coverage.lean) covers the scalar filter bounds and the higher occupation inequality. The matrix and optical steps use checked rational calculations and the stated analytic arguments. The clock, isolation, vacuum normalization and response errors remain assumptions when applying these implications to another experiment.

## Replay

Use the [parent environment](../README.md#replay) with SymPy and the deposited Level 1 chart of release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. From the research repository run

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_04.charge_release.coverage
p=model/candidate_laws/reciprocal_seam/openwave/row_04/charge_release/coverage
python3 -B -m "$m.certify" | diff -q - "$p/bounds.json"
python3 -B -m "$m.predict"
python3 -B -m unittest "$m.test_calibration" "$m.test_predict"
(cd Lean && lake env lean -j1 -DwarningAsError=true "../$p/Coverage.lean")
~~~
