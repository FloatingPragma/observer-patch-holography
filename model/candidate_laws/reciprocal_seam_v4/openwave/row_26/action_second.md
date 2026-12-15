# The second moment recovers the missing half-guide reading

**Keep the same six names together on each trial.** The [held-pressure preparations](held_pressure.md) give identical mean active prices. The frequency of simultaneous equalities on disjoint active pairs distinguishes them. Either visit's second moment, together with the adjacent means, predicts the missing determinant probability on half 012. No extra detector or controlled exchange is needed.

[Exact rates](action_second.json) · [Calculation](action_second.py) · [Operator and timing checks](test_action_second.py)

## 2a · A held comparison in one colour setting

Use the [Level 4 path](six_radii.md) of `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Index 288, 291, 290, 481, 483, 480 by 0 through 5. Keep the exterior and two parked lowers. Use the same supplied sweep-mode mixtures at t=−1/54, 0, +1/54. All count continuing records including waits. These are calculated follow-ups.

On each fresh trial all six report a name in the same basis before A. Keep every outcome. Form adjacent equality frequencies eᵢⱼ and count two joint events.

* E_A is the probability of equal names on 12 **and** on 34.
* E_B is the probability of equal names on 01, 23 **and** 45.

The equal names may differ between pairs. Hold out the equality of 288 and 290 on 02 until after prediction. This is a different statistic of the same word distribution. Independent copies can be used to separate sampling errors.

Write Pᵢⱼ for the odd projector. Set a=P₁₂+P₃₄ and b=P₀₁+P₂₃+P₄₅. With the common electric phase removed, the native generators for unit fractional exposure are (π/2)a and (π/2)b. Report moments in odd units below. Multiply the second moments and variances by (π/2)² for squared angular units. Individual squares Pᵢⱼ²=Pᵢⱼ give only the old means. The new terms are correlations within a visit.

## 1 · Why joint equalities measure the correlations

On any six-colour singlet, ⟨Pᵢⱼ⟩=1−2eᵢⱼ. For a matching of three disjoint pairs, the [joint sign sectors](mirror_sector.md) are 000, 011, 101, 110 and 111, each of rank one. This follows for every matching by relabelling. Complete A by 05 for this argument alone. Among the six letters there are two of each name, so equality on two pairs forces equality on the third.

The effect of the joint equality event, compressed to the singlet space, is supported on 000 because any equal pair is even. Its coefficient there is 1/3. Indeed the uniform mixture of ten product determinants gives I/5. Four products split all three pairs between the determinants. In each of these the second list of three distinct names matches the first with probability 1/6. The other products cannot pass. Thus the event has probability 1/15 on I/5 and effect Π₀₀₀/3. For any two pairs i,j of the matching, both being even is precisely sector 000. Therefore

    ⟨PᵢPⱼ⟩ = ⟨Pᵢ⟩ + ⟨Pⱼ⟩ − 1 + 3E,
    ⟨a²⟩ = 3⟨a⟩ − 2 + 6E_A,
    ⟨b²⟩ = 5⟨b⟩ − 6 + 18E_B.

The tests compress the actual word events and compare these identities on the whole five-dimensional space. This conversion applies at any given stop. The variance is the second moment minus the squared mean of the corresponding generator. It is different from the variance of a raw count of equal pairs.

## Recovering the held value

Now require the preparation ρ to repeat under F=BA. In a real orthonormal singlet basis both layer matrices are symmetric, so Fᵀ=AB=AFA†. The [five distinct phases](mirror_sector.md) imply that ρ is a polynomial in F. Consequently ρᵀ=AρA†. Every real symmetric observable has the same mean before A and before B, including these word effects. Reflection also commutes with F, giving equal means on reflected pairs. The tests propagate to the B stop independently.

Let o,m,i be odd means on 01,12,23 and d the determinant probability on 012. Trace each observable against I, Re F, Im F, Re F² and Im F², taking Hermitian parts with the physical adjoint. In the [five-row comparison](held_pressure.md), replacing the determinant row with the row for a² or b² gives determinant −9/16 or −81/64 respectively. Exact elimination gives

    36d = −37 − 8o − 82m + 47i + 35⟨a²⟩,
    81d = −57 − 158o + 78m − 43i + 35⟨b²⟩.

Using ⟨a⟩=2m and ⟨b⟩=2o+i also gives a prediction from just the two visit means and second moments,

    27d = −15 + 33⟨a⟩ − 37⟨b⟩ − 12⟨a²⟩ + 17⟨b²⟩.

All three predictions agree with d=1−(4/3)(e₀₁+e₁₂+e₀₂) using the held 02 statistic. No coefficient uses the measured contrast.

| t | E_A | E_B | ⟨a²⟩ | ⟨b²⟩ | d |
|---:|---:|---:|---:|---:|---:|
| −1/54 | 152/6885 | 197/9180 | 3004/2295 | 2087/510 | 605/8262 |
| 0 | 1/51 | 1/51 | 22/17 | 69/17 | 1/17 |
| +1/54 | 118/6885 | 163/9180 | 2936/2295 | 2053/510 | 367/8262 |

The means are 18/17 and 33/17 throughout. The variance slopes are therefore the second-moment slopes −4/5 and −9/5. Each recovers d′=−7/9. At the [balanced reference](three_balance.md) the logical entropy slope on either half is ln(8) d′.

With error at most ε on each equality and each joint frequency, the first prediction costs at most 16ε. Substitute ⟨a²⟩ to get coefficients −8,128,47 on o,m,i and 210 on E_A, all divided by 36. Each odd error costs at most 2ε. The held estimate costs 4ε. Thus at ε=.0005 even twice their combined allowance is less than the 7/243 contrast. This is a required precision for the comparison.

**Control.** Launch the product of determinants on 012 and 345. Its initial determinant weight is one. It fails sweep recurrence. At launch the second moments still obey the event identities, but the three inverse formulas give 43/54, 47/81 and 13/27. Recurrence is substantive.

## 2b · Scope of the stress test

The comparison closes a missing measurement on the specified sweep-steady family. The joint moments use both sides of the cut. Identifying them as a local material stress requires a physical regional assignment, a work or momentum comparison and an independent time calibration. No proper area response or ordinary gravitational coupling follows from the inversion. The [opposite-phase control](ordered_sign.md) separately tests changes outside the sweep-steady hypothesis.

Run from the RER root.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -W error -m "$m.action_second"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_action_second"
~~~
