# What if one electric phase intervenes?

The same prepared pair of pivots delivers the stock on **99.856288%** of
launches when one electric phase acts between the outward pivots. The
unconditional terminal detector still resolves twelve directions. The
probabilities differ from the original calibration by up to .019199.

[Preparation, graph and pins](README.md#the-whole-booked-detector) ·
[Calculation](phase.py) · [Records](phase.json) ·
[Finite-difference checks](test_phase.py)

## Count every launch

After the first pivot and before the second, apply once the factor
exp(−i Σ f²/108) from the [electric convention](../../../reciprocal_seam/SPEC.md#declared-construction).
Use either the two active links alone or those two and all four held
links. The active-only case is also obtained by compensating the held
reference phase. Include no face step, further phase insertion or change
of the booked service.

For label i put αᵢ = qᵢ²/108. Let hᵢ be the held sum of squared readings,
23 for each colour or 14 for either weak input, and use zero for the
active-only comparison. The two outward histories that deliver i have
the same amplitude 1/2 before phases. The history crossing first has
an extra phase exp(−2iαᵢ). Thus

    dᵢ = exp(−i(αᵢ+hᵢ/108)) cos αᵢ
    sᵢ = exp(−i(αᵢ+hᵢ/108)) sin αᵢ

are the arrival and stay amplitudes. The detector at 3 acts trivially
on a vacancy. Apply both return pivots on every copy. The missed branch
ends at 3 and leaves 18 vacant. At 18 record plus, minus or vacant,
with probabilities p₊, 1−p₊−p₀ and p₀. Here p₀=mean(|s|²)=.001437116
and p₊ is the original Born sum over residual sectors with column i
multiplied by dᵢ. The denominator counts every launch. No location
measurement, filtering or normalization intervenes.

## Which rank is measured?

| Phase | Maximum absolute shift over 904,320 probabilities | Chart 30 at ±π/6 | Chart 30 slopes at zero | Pooled slopes |
|---|---:|---|---|---|
| None | < 5 × 10⁻¹² | 9 / 10 / 12 | 5 / 10 / 11 | 12 / 12 / 12 |
| Active only | .015878 | 10 / 10 / 12 | 10 / 10 / 12 | 12 / 12 / 12 |
| All six | .019199 | 10 / 10 / 12 | 10 / 10 / 12 | 12 / 12 / 12 |

Each triple gives raw, corrected and joint ranks at tolerance 10⁻¹⁰.
The finite columns compare the two original signed settings, without
adjusting the angle. For slopes, take the derivative at identity of
the same response with the supplied port generator H. At chart C the
raw pair of arm and derivative is C, iHC. Left multiplication by C†
gives the corrected pair. The code evaluates the derivative of the
quadratic probability form F by (F(A+B)−F(A−B))/2 for delivered arm A
and derivative B. The two terms here are algebraic evaluations. The
tests check those slopes using physical small-angle probes. Pooling
retains separate reports over all 120 calibrated chart slots.

On chart 30 alone the unphased finite detector can see a direction
missing from its derivative. With the six-link phase the smallest joint
singular value is .004610 for the signed comparison and .002368 for
the derivative. These are numerical ranks, with no sample-size claim.

For D=diag(dᵢ), none of the entries vanishes. The twelve receiver
generators remain linearly independent after the congruence H↦D†HD.
The checked probability ranks describe detectability. Since |dᵢ| varies
with i, this congruence is not a unitary change of code and does not
establish bracket preservation, perfect five-level delivery or a
conserved energy for the pivot.

From the repository root run

    m=model.candidate_laws.reciprocal_seam_v4.research.pivot_gate
    .venv/bin/python -B -W error -m "$m.phase" --mounted
    .venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_phase"
