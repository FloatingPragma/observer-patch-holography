# Can any positive quadratic of two field records fit Q and BK?

**2a → 2b · One entropy slope misses by more than .2277 nats per unit p** under the point calibration below. This includes positive quadratics with coefficients outside the interpolation range. The result tests an assignment of regional matter stress to the two trit records.

[Measured slopes and calibration](q_joint.md) · [Reciprocal paths](../row_27/q_cone.md) · [Finite proof](QPositive.lean)

## What is held fixed

Use the same Level 202 r3000 simulated closures and the same balanced variation through p=½ as in [the joint comparison](q_joint.md). After closure Q and BK each keep their first electric trit. Their entropy derivatives are +ln 2 and −ln 2. Identifying those trits with the two bulk entropy readings on one physical slice is a premise.

Use unit action transfer and the [point hypothesis](../row_27/q_cone.md) with unit duration, reproducible release offsets, common causal speed and energy on the rim supports. The distances are in cN units for a common duration N. Fix one normalized nonnegative spatial profile per face across words, p and both temporal inputs. Each receiver can choose its own fixed nonnegative, 1-Lipschitz vacuum kernel. Write bᵢ for its mean on face i. The calibrated paths give b₀,b₁ ≤ b₃+3. Pairing gains to losses as in the path table costs at most 96+108=204. Thus the [first-write and difference slopes](q_joint.json) after weighting obey

    U = 52 b₃ + G − 32 b₀ − 34 b₁,       |U| ≤ 204,
    L = 52 b₃ + G +  4 b₀ +  2 b₁,        G ≥ 0,

where G is the contribution of the other six gaining faces. The launch slope vanishes on every face. Multiply these numbers by 2π/8748 for the proposed entropy derivative.

## Every constant scalar quadratic with unit static normalization

Use the same temporal matrix on every face, in the inner product obtained by polarizing its [centred density](face_balance.md). For scalar coordinates u,v at closure and the first write, any symmetric quadratic equal to u² when v=u has the form

    (1−a)u² + av² + β(v−u)²
      = ((1−a)u+av)² + (a+β−a²)(v−u)².

Positive semidefiniteness is exactly a+β ≥ a². In particular a may be negative or exceed one. The weighted slope is P = aU+βL.

* For a ≤ 0, P = (a+β)L − 36a(b₀+b₁) ≥ 0. BK needs a negative answer.
* For 0 ≤ a ≤ 2, β ≤ 0 gives P ≤ 408 at Q and β ≥ 0 gives P ≥ −408 at BK.
* For a ≥ 2, replace a+β by a² and discard a²G for a lower bound at BK,

      P ≥ 52a² b₃ + (4a²−36a)b₀ + (2a²−36a)b₁.

  Through a=9, both last coefficients are nonpositive. Substitute b₃+3 at each. The result is (58a²−72a)b₃ + 18(a−6)² − 648 ≥ −648. Above 9 the b₀ coefficient is nonnegative and the b₁ coefficient is at least −162, giving P ≥ −486.

Consequently one absolute error is at least ln 2 − 4π/27 > .2277. This bound uses exact inputs. The [Lean proof](QPositive.lean) starts from the two measured coefficient rows and the stated kernel bounds. It does not derive physical simultaneity, a common clock conversion, support localization or the regional identification. A change in those premises, an independent stress, spatial couplings or a longer temporal filter remains outside the exclusion.

From `Lean/` run `lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam_v4/openwave/row_26/QPositive.lean`.
