# Can a 2+1D surface account for gravity in 3+1 dimensions?

**The dimensions work. The first discriminating test is whether observers can read a change of the boundary contribution while recovering the same matter measurements.** A fixed encoding on a single full matrix algebra fails this test. A code with shared labels permits either sign. This leaves a specific surface comparison to establish on v4.

[Experiment plan](../GRAVITY_PLAN.md) · [One observer's field entropy](strip_limit.md) · [Two-sector calculation](sector_area.py) · [Readings](sector_area.json) · [Tests](test_sector_area.py) · [Finite implications in Lean](SectorTest.lean)

## What comes from AdS/CFT?

A 2+1 dimensional boundary has the right dimension for a 3+1 dimensional gravitational dual. The [ABJM example](https://arxiv.org/abs/0806.1218) supplies a particular interacting theory in an appropriate large-rank regime. In the same convention a 3+1 dimensional boundary would point to a 4+1 dimensional bulk. In the direct OPH comparison the 3+1 Maxwell field supplies the **matter inside** the proposed geometry.

[Faulkner and collaborators](https://arxiv.org/abs/1312.7856) use the vacuum ball first law δS = δ⟨K⟩ for every boundary ball. The gravitational dictionary turns the two sides into an extremal-surface term and a boundary charge. Their difference gives an integral constraint on the linearized gravitational equations about AdS. A sufficient family of balls determines the local equations. The entropy functional selects the gravity theory. With [bulk entanglement corrections](https://arxiv.org/abs/1307.2892), [Swingle and Van Raamsdonk](https://arxiv.org/abs/1405.2933) relate the correction to a matter source in that setting.

The OPH comparison instead asks for stationarity on a small **rest ball at fixed proper volume**. An extremal surface anchored to a boundary disk is a different cut. Even when the two surface dimensions coincide, transferring the equation requires an identified correspondence for the regions, modular responses, entropy and gravitational coupling. A vacuum two-point match alone leaves each of these open. The [Jacobson route](https://arxiv.org/abs/1505.04753) works directly in the dimension of the reconstructed spacetime, conditional on entanglement equilibrium and its other assumptions.

## A reusable finite part of the holographic argument

In [Harlow's fixed finite code](https://arxiv.org/pdf/1607.03901#page=25), take a fixed physical split A and B and exact complementary recovery of a logical algebra M and its commutant. A can read M, B can read its commutant. A sector α is a classical label readable on both. The identity at equations 5.26–5.28 gives

    S_A = S_M + ⟨Z⟩,
    S_M = H(p) + Σ pᵅ S(ρᵅ),       ⟨Z⟩ = Σ pᵅ ℓᵅ,       ℓᵅ=S(χᵅ_A).

The edge entropy ℓᵅ of the fixed auxiliary pair is log rank only if its occupied spectrum is flat. Identify ⟨Z⟩ with η times independently surveyed area up to a function of fixed volume **before** using it in the gravity argument. Include the shared-label entropy H(p) once. No part of the code theorem says that S_A is stationary.

If M is a factor the edge term is constant [equation 4.21](https://arxiv.org/pdf/1607.03901#page=19). Even with several sectors, a continuous unitary path from the identity normalizing all of M must fix each of its finitely many minimal central projections. It can only permute them and the permutation cannot jump. Mixtures of such paths also keep p fixed. The same holds for any channel whose dual fixes those projections. If s=δS_M is strictly positive after errors, this **excludes** stationarity or an upper ceiling on that path with this identification. This is a finite obstruction on the stated code. The effective field being a factor by itself does not imply that the full v4 code has trivial centre.

At fixed code and volume, if s+δ⟨Z⟩≤ε, one needs

    s−ε ≤ −Σ δpᵅ ℓᵅ ≤ (1/2) Σ |δpᵅ| · (max ℓᵅ − min ℓᵅ).

Subtract the midrange using Σδpᵅ=0. With fixed sector volumes and Σδpᵅ Vᵅ=0 one can first subtract any λVᵅ from ℓᵅ. A moving boundary, changing encoding or changing edge preparation has an extra derivative. These are separate hypotheses to check.

## 2a · Same code, same field, opposite entropy slopes

On each copy A reads a field bit and a flag. B reads the same flag. Give both sides one additional edge bit. The encoding sends |α,f⟩ to copies of α on A and B, field f on A, and a product |00⟩ for α=0 or a Bell pair for α=1. The [exact checks](test_sector_area.py) verify recovery on matrix units including coherences within each block. The supplied volume label is identical. No gravitational dynamics enter this finite control.

Prepare the field with probabilities (3/4−t,1/4+t) and the flag independently with probabilities (1/2+ct,1/2−ct). Compare t=0 and ±1/8. The logical slope is ln 3 since H(p) has zero derivative at the balanced reference. The edge slope is −c ln 2. Changing c changes only the preparation.

| c | A sees field one at +1/8 | Either side sees edge one at +1/8 | Surface entropy slope at zero |
|---:|---:|---:|---:|
| 0 | .375 | .2500 | ln 3 |
| 1 | .375 | .1875 | ln(3/2) |
| 2 | .375 | .1250 | ln(3/4) |

Thus complementary recovery and identical field readings are compatible with opposite surface slopes. Choosing c to enforce cancellation would insert the missing result. The code does predict which edge comparison distinguishes the alternatives. A coherent flag superposition and its dephased version have identical single-side reductions. A joint flag-phase test separates them, as the checks verify.

## Minimal next comparison

Identify a common recoverable region on the law. Establish which sectors both sides can distinguish, including failures. Use an ordinary preparation to calibrate their edge entropies and proper area per unit. Determine whether the measured source changes the weights or another independently identified contribution. For a fixed readout, the [four pulse settings](pulse_contrast.md) predict the required derivative from finite preparations. Verify the same calibration on a second independent radius or transfer. If sectors carry further matter entropy, recompute s including it. The [survey](ball_survey.md) supplies a separate way to test the geometric identification. Exact recovery or a sector change on a synthetic code alone earns no gravity grade.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$m.sector_area"
.venv/bin/python -B -m pytest -q -o consider_namespace_packages=true --pyargs "$m.test_sector_area"
(cd Lean && lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam_v4/openwave/row_26/SectorTest.lean)
~~~
