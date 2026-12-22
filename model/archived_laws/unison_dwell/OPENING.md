# Counter’s first rate and maximum randomness

**1 and 2a · Completed records.** Home 0 and the last home agree on the active
digest in each of the [eight Counter settlements](manifest.json). The first
rate at each corner gives an opening variance estimate of **1.482** with a
conditional 95% interval **1.275–1.748**. This tests the prescribed thermal
opening on a specified instrument. The first share is one in several
variants, so the comparison cannot identify the [Counter feedback](COUNTER.md).

[Reader](opening.py) · [All eight results and receipts](opening.json) ·
[Checks](test_opening.py) · [Base entropy argument](../unison/randomness/README.md)

## The measured projection

Use each [delivered history](read.py) after both seals. Keep the load record
through the stop, including opening loads, priorities and transfers. Write A
for at least one active pass. For A retain the first rate vector before the
first counter update. For zero writes retain only the load record. No field
sample or log score is assigned to an absent rate. All eight runs had A.
Delivery versions add no samples.

Condition on the actual load path. In the ideal [instrument](../unison/candidate.py)
the equal-precision seam difference cancels the common signal at every
pass. Its fresh noise determines the split independently of the first
rate, apart from the known transfer entering that rate. Thus conditioning
on later load decisions and the stop introduces no rate selection.
Conditioning on later **counter bits** would select rates and is excluded.

Let G be the weighted edge gradient of the supplied round chart, J the
first recorded gains and K = GᵀG + 3I/(8R²). All initial counters vanish,
so the curvature correction vanishes. With h = s = 1/3 the recorded rate
minus JG has mean zero. Its covariance for common opening variance a is

    a (I + h²K²/4) + sK/4 + I/(2s).

The terms come from the two independent opening quadratures, edge and pin
recoil, and rate imprecision. No simulator coordinates enter the reader.
Project this residual on each unit eigenvector of K with eigenvalue kᵢ and
divide by √(1 + h²kᵢ²/4). The resulting Uᵢ are independent centred normals
with variances a + nᵢ, where nᵢ = (skᵢ/4 + 1/(2s))/(1 + h²kᵢ²/4).
Only one combination per corner is visible.

Estimate a by averaging Uᵢ² − nᵢ. Invert the central chi-square interval
for Σ Uᵢ²/(a+nᵢ). The likelihood comparisons below use the same recorded
paths, in nats, with nominal v = 1.5, cold 0.5 and hot
w = 1/2 + 1/(√2−1). They exclude load probabilities.

| Runs | Directions | Estimate | 95% interval | Nominal minus cold | Nominal minus hot |
|---|---:|---:|---:|---:|---:|
| Four Level 1 | 168 | 1.755 | 1.318–2.487 | 25.32 | 3.28 |
| Four Level 2 | 648 | 1.411 | 1.172–1.689 | 46.87 | 33.57 |
| Pooled | 816 | 1.482 | 1.275–1.748 | 72.20 | 36.85 |

Pooling assumes independent preparations with common variance and known
gains. The checks overlap. L1-41502 alone favours hot by 0.33 nats.
The records contain 464 opening nonsingles among 1,600 homes, against
457.14 expected. Neither result proves an exact ensemble constraint.
A classical Gaussian instrument gives the same opening likelihood.

## A3 on this projection

Fix the graph with N homes. Score the two public projections just defined
and their agreed joint copy with positive weights. They determine only this
projected law. The nominal law σ chooses opening loads with weights 1,5,1.
The reference τ chooses uniform loads and the hotter opening w. Both use
the same priorities, fair splits, stop and detector calibration. Copies do
not multiply the measured likelihood.

Let C count initial loads unequal to one, Vᵢ = v+nᵢ, Wᵢ = w+nᵢ and
bᵢ = 1/Vᵢ − 1/Wᵢ > 0. Dividing the load probabilities and conditional
normal densities on each patch gives

    log(dσ/dτ) = N log(15/7) − C log 5
               + 1_A · ½ Σ [log(Wᵢ/Vᵢ) − bᵢ Uᵢ²].

Allow correlated competitors ρ on the same support. Impose at each size

1. Eρ C ≤ 2N/7.
2. Prρ(A) ≥ 1 − 2(6/7)ᴺ + (5/7)ᴺ, the nominal probability of both a vacancy and a double.
3. Eρ[Σ bᵢ Uᵢ² | A] ≤ Σ bᵢ Vᵢ.

The last budget pools all directions with likelihood weights set by the
chosen comparison. Per-direction bounds also suffice. Under σ all three
are equalities. At A the expected rate term under ρ is at least its
nominal expectation d = ½ Σ [Vᵢ/Wᵢ − 1 − log(Vᵢ/Wᵢ)] > 0. At zero writes
the term vanishes. The opportunity and opening bounds therefore give

    D(ρ‖τ) − D(σ‖τ) = D(ρ‖σ) + (Eρ − Eσ) log(dσ/dτ) ≥ D(ρ‖σ).

The weighted sum selects σ uniquely on this cover. Only the first
opportunity matters because further writes add no scored rates.

**Removing the opportunity bound.** Conditional on C = 2 and fixed
positions of those two homes, the four assignments of 0 and 2 are equally
likely under σ. Give the two equal assignments total probability
f = 1/(1 + exp(−d)), divided equally. Split the rest equally between the
unlike assignments. Keep nominal conditional services and rates and all
other openings. The one-home marginals and both remaining budgets survive.
Equal assignments give zero writes. The change in cost conditional on C = 2 is

    f log(2f) + (1−f) log(2(1−f)) + (½−f)d = −log cosh(d/2) < 0.

This rival lowers cost even though these openings are rare. Conversely
without the variance budget the hotter rates cost less. The constraints
supply the thermal scale and opening opportunity. The proof does not
extend to the full adaptive journal, rounded outcomes or unseen quantum
degrees of freedom.

From the repository root run `python -B -m model.candidate_laws.unison_dwell.opening`
and `python -B -m pytest -q model/candidate_laws/unison_dwell/test_opening.py`.
