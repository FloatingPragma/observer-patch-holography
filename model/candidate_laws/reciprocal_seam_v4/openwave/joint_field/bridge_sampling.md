# Can six integer bridge settings predict a live face?

**They predict both a charge transfer and a distant electric signal if one contact has a bounded linear coupling to the incident field.** Even a reversible, charge-preserving action can evade that condition. The control below gives over 74% transfer where the bounded linear calculation predicts about 50%, with identical results on every registered tree.

[Registered operation](../../SPEC.md#the-local-comparison) · [Conditional joint action](ACTION.md) · [Calculation](bridge_sampling.py) · [Predictions](bridge_sampling.json) · [Independent checks](test_bridge_sampling.py)

## 2a · Read a single bridge

Use fresh preparations on the Level 1 chart, release 20261203-electric-seams-v1, seed 2026120113, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. The archive supplies contacts. Isolate 0–16 and put a lower at the chosen first end and an upper at the second. Keep 12 fixed with charge q=−3,0,1. Balance with 3−q colours at 1 through 3−q. The tests route the charges on the recorded graph and check both words against every divergence.

Write x for the outward electric reading from the first end before transfer. With the first end at 0 it is −q. With the first end at 16 it is q−3. Thus x ranges over −6,−3,−2,−1,0,3. The exchanged word adds J=3. The second end asks where the lower is after one continuing record. On fresh copies use the first word alone, then equal superpositions with second amplitude relative to first of 1 and i. Include the corresponding flux in each alternative. Both phase preparations require a calibrated apparatus. Denote the three probabilities of the second word by p,r,j.

## Which variations give a prediction?

Keep the inherited magnetic shear and pure electric translation of [the first-contact test](FIRST.md). Use the **same** two-word electric operation on all contacts after orienting from the lower and removing scalar phase. Assume the following.

* At fixed x the determinant-one part V is symmetric. A real palindromic electric Hamiltonian suffices. Under complex conjugation it reverses the pulse. For the full comparison put half the magnetic shear on each side, transporting preparation and terminal questions as in [the change of boundary](order_vacuum.md).
* Its traceless generator during one exposure is H₀(s)+x H₁(s) with ∫‖H₁‖ds ≤ β=χJ=1/36. The schedule and mixing may vary within the exposure, independently of x. The [split action](ACTION.md) satisfies this since its diagonal difference is 2β(x+J/2). The bound also permits coupling 2βx to a time-dependent two-word effect between zero and identity, after trace removal. The exposure parameter orders the action and supplies no physical seconds.

By inserting H₁ at n ordered positions in the unitary propagator, ‖V⁽ⁿ⁾‖≤βⁿ. Symmetry gives

    V = [[a, i b],[i b, a*]],     b real,
    b²=p,      −i b a* = r−1/2 + i(1/2−j).

All six p exceed .49. Since adjacent x differ by at most three, the first derivative bound fixes a common sign for b. Either overall sign gives identical predictions. Use the degree-five interpolant L of V.

For a normalized incident word vector v, average over the [10–11 preparation](FIRST.md#what-the-observers-do) with x Gaussian of mean μ and variance 5.279100481. Let P project onto the second word. Use identical coherent second-word phase conventions on 0–16 and 10–11, with the field prepared at the same boundary of the electric pulse. The two held predictions use

    Probability at 11 = mean ‖P L v‖²,
    D = mean Re ⟨L v, i L′ v⟩/(2β) + 1/2 − ⟨v,Pv⟩,
    Electric half-contrast at 0–3 = −(2/87) J D.

For the exact V these formulas follow by conjugating the field momentum −i∂ₓ through the electric multiplication and then applying the magnetic shear. The [impulse bank](FIRST.md#derivation-from-the-earlier-calibration) fixes the factor 2/87. Subtract each arm's own parked mean. Take half the difference between v and its orthogonal word, both with the same translated field preparation. An unknown x-dependent scalar phase cancels only in these matched half-contrasts. Assume it is differentiable and that the separate parked-subtracted readings have finite Gaussian first moments. Indeed iV†V′ is traceless and the parked charge contribution to the half-difference is ⟨P⟩−1/2. This is why the action derivative can be read without an absolute price.

| μ | Sharp probability | Sharp vs exchanged half-contrast | Strict probability | Strict vs plus half-contrast |
|---:|---:|---:|---:|---:|
| −1 | .49925919 | −.01251962 | .50880387 | −.00022103 |
| 0 | .49899172 | −.01251574 | .52639744 | −.00066289 |
| 1 | .49845713 | −.01250799 | .54394858 | −.00110414 |

The strict vector has relative sign −1. The calculation uses only the earlier field calibration and bridge probabilities. Tests compare with the separate matrix-exponential and field calculation. These are predictions for a supplied extension.

## Bounds and the missing premise

Let W=∏ⱼ(z+|μ−xⱼ|), z=|x−μ|. Let B sum the products with one factor j omitted, each divided by ∏ₖ≠ⱼ |xⱼ−xₖ|. With absolute error e≤10⁻⁸ per probability, the recovered matrix error is below 4e by the displayed inverse and p>.49. Set

    A=β⁶W/6! + 4e B,        C=dA/dz + β⁷W/7!.

Then ‖V−L‖≤A and ‖V′−L′‖≤C. The interpolation remainder is the nodal product times the sixth divided difference. The latter averages the sixth derivative over the simplex of volume 1/6!. Differentiating its moving argument adds one barycentric weight, giving 1/7!. The expected errors are bounded by the Gaussian averages of A(2+A) and (2/87)J[βA+(1+A)C]/(2β). At e=0 these are below 5×10⁻⁸ and 3×10⁻⁸. At e=10⁻⁸ they are below .000033 and .000017. The forecasts use seven Gauss nodes, exact for the interpolated polynomials. Numerical rounding, field calibration and sampling require separate allowances.

**If every integer were available.** Exact agreement with the registered bridge formula at all nonnegative integers would fix V on the whole real line up to sign. The native transfer is nonzero at every integer, since g²+d² cannot equal a squared integer multiple of π. For two candidate V's the sign matching their samples cannot alternate. Consecutive matrices move by at most β on either path, whereas opposite signs would require distance at least 2−β. After fixing this sign, interpolate on 1,…,n. The difference at any fixed real x is bounded by 2βⁿ∏ⱼ₌₁ⁿ(1+|x|/j), which tends to zero. This is a uniqueness statement for the relative operation in the stated class. The finite chart only provides the six settings above.

**Control.** On unequal-charge contacts replace g by g(1+sin²πx) in the electric generator. This commutes with full exchange because the write is integral. It preserves endpoint reversal, charge balance, the zero-exchange limit and time reversal in the same symmetric convention. It agrees exactly on all integer inputs. In the continuous sharp trial at μ=0 its transfer is at least .74522. Indeed for rate G and d=β(x+J/2),

    G² sinc²(√(G²+d²)) ≥ sin²G − G² d²/3 ≥ (1+sin²πx)/2 − π²d²/12.

Here sinc uses radians. The first bound follows by differentiating sinc²(√s)=2∫₀¹(1−u)cos(2u√s)du, the second by concavity on [π/4,π/2]. Average with the given Gaussian. This rival violates the linear exposure premise.

The test locates a choice that the bridge records and reversibility leave open. It neither alters the booked gauge service nor proves full gauge covariance on circuits. [Fixed-contact energy](fixed.md), switching work, stable binding, and interpreting any action variation as gravitational stress remain separate questions.

Run from RER with `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.joint_field.bridge_sampling` and check the adjacent test with pytest and `-o consider_namespace_packages=true`.
