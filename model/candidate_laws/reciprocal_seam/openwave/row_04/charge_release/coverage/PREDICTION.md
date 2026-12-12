# What the specified source predicts for the extra collector

**About 161 successes per million prepared triples**, with squared Bell overlap 0.97687 after success on the phase-corrected source. The [receiver bounds](FILTER.md) allow many different sources. The forecasts here use the actual [launch model](../PROOF.md#return-to-blank-and-release) and assume an additional collector can coherently count and filter two field modes. Observers 52 and 56 have only the original electric measurements. No such collector was run.

[Calculation](predict.py) · [Predictions](prediction.json) · [Independent number sum](test_predict.py)

| Opening | Release per triple | Nonempty | Exactly one | Filter succeeds | Success per million triples | Bell overlap |
|---|---:|---:|---:|---:|---:|---:|
| Compensate the three phases | 0.00073371 | 0.255355 | 0.255076 | 0.219496 | 161.05 | 0.976868 |
| Omit compensation | 0.00089972 | 0.208062 | 0.207834 | 0.178863 | 160.93 | 0.975292 |
| Record the position | 0.04687500 | 0.002872 | 0.002867 | 0.002474 | 115.96 | 0.488242 |

Nonempty, exactly one and filter success are conditional on release. Counts concern just the chosen two-mode span. The Bell overlap compares all filter successes with the retained reference. It can be read from (1 + XX − YY + ZZ)/4 on independent copies. A marked position greatly increases the original blank returns, yet its output falls below the separable ceiling of one half. Keep every flag independent of the later reference setting and sign.

## Sum over the other modes

Use the three displacement columns d, reference coefficients L and coherent overlaps M from the source calculation, setting M to the identity for permanently marked positions. Write Z = tr(L†ML). The probability of release is (3/8)Z/16, including the original one-moved selection and three blank returns.

Let Aᵣᵢ = conjugate(Dᵣᵢ)cᵢ with the deposited detector and signed receiver weights. Write y = Ad and P = y†(AA†)⁻¹y. P is the Gram matrix of the displacements projected onto the two-dimensional span in orthonormal coordinates. Requiring vacuum in that span removes the factor exp(Pⱼᵢ) from each full coherent overlap. Thus Kⱼᵢ = Mⱼᵢ exp(−Pⱼᵢ) still sums over all spectator occupations. With ⊙ entrywise multiplication, set

    J(X) = tr[L†(K ⊙ X)L] / Z,      uᵢ = Σᵣ Lᵢᵣ yᵣᵢ .

The vacuum and exactly-one probabilities are J(all ones) and J(P). The [filter](FILTER.md#the-success-flag-and-the-bell-reading) gives s₁ = J(y†y) and t₁ = u†Ku/Z. Success has probability s₁/0.08569, followed by squared Bell overlap t₁/(2s₁). No measured witness enters this calculation.

**Independent check.** Expand the coherent amplitudes through seven total quanta in the two selected directions and three spectator directions containing all remaining displacements. Each column has squared norm below 0.02. Its Poisson tail above seven is at most 0.02⁸/8! by the eighth factorial moment. Cauchy's inequality for the three histories and ‖L‖² summed over entries equal to two give at most six times this tail before division by Z. The direct number sum and three Pauli products agree within 10⁻¹². Requiring the spectators to be empty would reduce the compensated success to 0.217463. After 150 local field comparisons, following the freely rotating modes preserves the predictions. Holding the original collector directions fixed reduces success to 0.058772.

## Replay

Use the [parent environment](../README.md#replay) with the deposited Level 1 chart of release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. The receipt stores model probabilities rounded to twelve decimals. These are simulated means without a sampling claim.

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_04.charge_release.coverage
python3 -B -m "$m.predict"
python3 -B -m unittest "$m.test_predict"
~~~
